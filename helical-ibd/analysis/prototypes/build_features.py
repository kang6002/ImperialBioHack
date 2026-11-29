import numpy as np, pandas as pd, scipy.sparse as sp, json, ssl, urllib.request, certifi, re, os
L="helical-ibd/results/prototype/"
F=pd.read_csv(L+"features.csv",index_col=0)   # base 9 features + y,w on the expressed universe
R="archive/v1/helical-ibd/results/"
cc=pd.read_csv(R+"celltype_cpm.csv").set_index("ensembl_id")
h=pd.read_csv("data/external/hgnc_complete_set.txt",sep="\t",dtype=str,usecols=["symbol","ensembl_gene_id","prev_symbol","alias_symbol","gene_group","locus_group"])
h=h.dropna(subset=["ensembl_gene_id"]).drop_duplicates("ensembl_gene_id")
s2e=dict(zip(h.symbol,h.ensembl_gene_id))
for col in ["prev_symbol","alias_symbol"]:
    for s,e in zip(h[col],h.ensembl_gene_id):
        for x in (s.split("|") if isinstance(s,str) else []): s2e.setdefault(x,e)
for s,e in zip(cc.atlas_symbol,cc.index): s2e.setdefault(s,e)
U=F.index
# ---------- A: protein class (HGNC gene groups) + location (OT subcellular) + ubiquity
gg=h.set_index("ensembl_gene_id").gene_group.reindex(U).fillna("").str.lower()
cls={"cls_receptor":r"receptor","cls_kinase":r"kinase","cls_cytokine":r"interleukin|chemokine|tumor necrosis factor|tnf superfamily|interferon|growth factor|cytokine",
     "cls_cd_molecule":r"\bcd molecules","cls_gpcr":r"g protein-coupled","cls_ion_channel":r"channel","cls_enzyme":r"phosphatase|peptidase|protease|transferase|hydrolase|oxidoreductase|dehydrogenase|ase\b",
     "cls_tf":r"transcription factor|zinc finger|homeobox|basic helix"}
for k,p in cls.items(): F[k]=gg.str.contains(p,regex=True).astype(float).values
ctx=ssl.create_default_context(cafile=certifi.where())
locf=L+"ext/ot_locations.json"
if os.path.exists(locf): loc=json.load(open(locf))
else:
    loc={}; ids=list(U)
    q="query($ids:[String!]!){targets(ensemblIds:$ids){id subcellularLocations{location}}}"
    for i in range(0,len(ids),200):
        body=json.dumps({"query":q,"variables":{"ids":ids[i:i+200]}}).encode()
        d=json.load(urllib.request.urlopen(urllib.request.Request("https://api.platform.opentargets.org/api/v4/graphql",data=body,headers={"Content-Type":"application/json","User-Agent":"generic-client"}),timeout=120,context=ctx))
        for t in d["data"]["targets"]: loc[t["id"]]=[x["location"] for x in (t["subcellularLocations"] or [])]
    json.dump(loc,open(locf,"w"))
def has(g,pat,neg=r"exosome|vesicle"):
    return float(any(re.search(pat,l,re.I) and not re.search(neg,l,re.I) for l in loc.get(g,[])))
F["loc_secreted"]=[has(g,r"secreted|extracellular space") for g in U]
F["loc_surface"]=[has(g,r"cell membrane|plasma membrane|cell surface|single-pass|multi-pass") for g in U]
lin=["Enterocyte","Stem cell","Secretory","Plasma B cell","B cell","T cell","Fibroblasts","Myeloid_other","Mesenchymal_other","Neutrophil_like","Macrophages"]
X=cc.reindex(U)[lin].fillna(0).values; Xl=np.log1p(X); mx=Xl.max(1,keepdims=True)
F["ubiq_tau"]=np.where(mx[:,0]>0,(1-Xl/np.where(mx==0,1,mx)).sum(1)/(len(lin)-1),0)  # tau: 1 = specific, 0 = ubiquitous
F["ubiq_n_groups"]=(X>=10).sum(1)
# ---------- B: cross-talk (ligand-receptor)
lr=pd.read_csv(L+"ext/lr.tsv",sep="\t")
lr["s"]=lr.source_genesymbol.map(s2e); lr["t"]=lr.target_genesymbol.map(s2e); lr=lr.dropna(subset=["s","t"])
focmax=cc.select_dtypes("number").filter(regex="^(Fibroblasts|Macrophages|Monocytes|Neutrophil)").max(1)
de=F.de_signed
F["is_ligand"]=U.isin(lr.s).astype(float); F["is_receptor"]=U.isin(lr.t).astype(float)
pairs=pd.concat([lr[["s","t"]].rename(columns={"s":"g","t":"p"}),lr[["t","s"]].rename(columns={"t":"g","s":"p"})])
pairs["p_cpm"]=np.log1p(pairs.p.map(focmax).fillna(0)); pairs["p_de"]=pairs.p.map(de).fillna(0)
gp=pairs.groupby("g")
F["partner_focus_logcpm"]=gp.p_cpm.max().reindex(U).fillna(0).values
F["partner_up"]=gp.p_de.max().reindex(U).fillna(0).values
# ---------- C: upstream-driver score (mean DE of downstream stimulated targets)
sg=pd.read_csv(L+"ext/signal.tsv",sep="\t"); sg=sg[(sg.is_directed==True)]
sg["s"]=sg.source_genesymbol.map(s2e); sg["t"]=sg.target_genesymbol.map(s2e); sg=sg.dropna(subset=["s","t"])
sg["sign"]=np.where(sg.is_stimulation==True,1.0,np.where(sg.is_inhibition==True,-1.0,0.0)); sg=sg[sg.sign!=0]
sg["t_de"]=sg.t.map(de)
sg=sg.dropna(subset=["t_de"])
g=sg.assign(v=sg.sign*sg.t_de).groupby("s")
drv=g.v.mean(); n=g.v.size()
F["driver_score"]=drv.where(n>=5).reindex(U).fillna(0).values
F["n_downstream"]=np.log1p(n.reindex(U).fillna(0).values)
# ---------- D + E: donor consistency and co-expression centrality from pseudobulk
D="data/processed/"
obs=pd.read_csv(D+"pb_obs.csv",index_col=0); genes=pd.read_csv(D+"genes.csv"); C=sp.load_npz(D+"pb_counts.npz").tocsr()
gidx=pd.Series(np.arange(len(genes)),index=genes.gene_ids); cols=gidx.reindex(U).values
labs=["Fibroblasts","Macrophages CD163-hi","Macrophages CD163-lo","Macrophages ITGA4+","Monocytes S100A8/9+"]
cons=[]; cents=[]
for lab in labs:
    m=((obs.group==lab)&(obs.n_cells>=10)).values; o=obs[m]; M=C[np.where(m)[0]]
    tot=np.asarray(M.sum(1)).ravel(); Y=np.asarray(M[:,cols].todense())/tot[:,None]*1e6
    hl=(o.condition=="Healthy").values; il=(o.condition=="CD_inflamed").values
    if hl.sum()>=5 and il.sum()>=5:
        q75=np.percentile(Y[hl],75,axis=0); cons.append((Y[il]>q75).mean(0))
    if lab in ("Fibroblasts","Macrophages CD163-hi"):
        Z=np.log1p(Y); Z=(Z-Z.mean(0))/ (Z.std(0)+1e-9)
        deg=np.zeros(Z.shape[1])
        for i in range(0,Z.shape[1],2000):
            r=(Z[:,i:i+2000].T@Z)/Z.shape[0]; deg[i:i+2000]=(np.abs(r)>0.6).sum(1)-1
        cents.append(np.log1p(deg))
F["donor_consistency"]=np.max(np.vstack(cons),0)
F["coexpr_degree"]=np.max(np.vstack(cents),0)
F.to_csv(L+"features_ext.csv"); print("features:",F.shape, "| new columns:",[c for c in F.columns if c not in ("y","w")][9:])
