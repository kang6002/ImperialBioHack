import numpy as np, pandas as pd, glob, warnings; warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score
R="archive/v1/helical-ibd/results/"; OUT="helical-ibd/results/prototype/"
# ---- universe: expressed >=5 CPM in a focus cell state
cc=pd.read_csv(R+"celltype_cpm.csv"); num=cc.select_dtypes("number")
foc=[c for c in num.columns if c.startswith(("Fibroblasts","Macrophages","Neutrophil","Monocyte")) and c not in("focus_cpm","focus_share")]
allc=[c for c in num.columns if c not in("focus_cpm","focus_share")]
F=pd.DataFrame({"ensembl_id":cc.ensembl_id,"focus_max":num[foc].max(1),"any_max":num[allc].max(1)}).set_index("ensembl_id")
F=F[F.focus_max>=5].copy()
F["log_focus_cpm"]=np.log10(F.focus_max+1); F["specificity"]=np.log2((F.focus_max+1)/(F.any_max+1))
# ---- DE features (primary labels) + monocyte-state DE (exploratory)
def de_feats(files):
    d=pd.concat([pd.read_csv(f,usecols=["ensembl_id","log2FC","padj","replicated"]) for f in files])
    d["signed"]=np.sign(d.log2FC)*np.minimum(-np.log10(d.padj.clip(1e-50)),50)
    d["rep"]=d.replicated.astype(str).str.lower().eq("true").astype(float)
    g=d.groupby("ensembl_id")
    return g.signed.max(), g.log2FC.max(), g.rep.max()
prim=glob.glob(R+"de/de_*_inflamed_vs_healthy.csv"); mono=[f for f in glob.glob(R+"de/exploratory/de_*_inflamed_vs_healthy.csv")]
s,l,r=de_feats(prim); F["de_signed"]=s; F["de_log2fc"]=l; F["de_replicated"]=r
s2,l2,_=de_feats(mono); F["de_signed_inflam_states"]=s2
unin=glob.glob(R+"de/de_*_uninflamed_vs_healthy.csv"); s3,_,_=de_feats(unin); F["de_signed_uninflamed"]=s3
# ---- Geneformer axis feature (primary labels, ITGA4+ excluded)
ax=pd.read_csv(R+"axis_gene_assoc.csv"); ax=ax[ax.label.isin(["Fibroblasts","Macrophages CD163-hi","Macrophages CD163-lo"])]
F["axis_rho"]=ax.groupby("ensembl_id").rho.max(); F["axis_rho_cd"]=ax.groupby("ensembl_id").rho_cd.max()
feats=["log_focus_cpm","specificity","de_signed","de_log2fc","de_replicated","de_signed_inflam_states","de_signed_uninflamed","axis_rho","axis_rho_cd"]
F[feats]=F[feats].fillna(0)
# ---- labels: specific inhibitor phase>=2, not agonist-only, in universe; graded weights
pc=pd.read_csv(R+"prior_clinical.csv"); pos=pc[(pc.max_stage_specific_inhibitory>=2)&(pc.agonist_only!=True)]
st=pos.set_index("ensembl_id").max_stage_specific_inhibitory
F["y"]=F.index.isin(st.index).astype(int)
F["w"]=1.0; F.loc[F.y==1,"w"]=st.reindex(F[F.y==1].index).map(lambda s: 3.0 if s>=4 else 2.0 if s>=3 else 1.0).values
P=F[F.y==1]; U=F[F.y==0]
print(f"universe {len(F)} genes | positives {len(P)} (approved {(P.w==3).sum()}, ph3 {(P.w==2).sum()}, ph2 {(P.w==1).sum()}) | features {len(feats)}")
F[feats+["y","w"]].to_csv(OUT+"features.csv")
# ---- learning curve: hold out 20% of positives; train on fraction f of the remaining positives + all unlabeled (minus held-out-sized unlabeled test)
rng=np.random.default_rng(0); fracs=[0.25,0.5,0.75,1.0]; R_=30; rows=[]
for rep in range(R_):
    pidx=rng.permutation(P.index); n_te=max(1,int(round(0.2*len(P)))); te_p=pidx[:n_te]; tr_p_all=pidx[n_te:]
    uidx=rng.permutation(U.index); te_u=uidx[:int(0.2*len(U))]; tr_u=uidx[int(0.2*len(U)):]
    for f in fracs:
        tr_p=tr_p_all[:max(3,int(round(f*len(tr_p_all))))]
        tr=F.loc[np.concatenate([tr_p,tr_u])]
        sc=StandardScaler().fit(tr[feats]); m=LogisticRegression(C=0.3,max_iter=2000)
        m.fit(sc.transform(tr[feats]),tr.y,sample_weight=tr.w*np.where(tr.y==1,len(tr_u)/max(1,len(tr_p)),1.0))
        te=F.loc[np.concatenate([te_p,te_u])]; p=m.predict_proba(sc.transform(te[feats]))[:,1]
        auc=roc_auc_score(te.y,p)
        # recall@100 when ranking ALL non-training genes (as the final pipeline would)
        cand=F.drop(index=tr_p); sc_all=m.predict_proba(sc.transform(cand[feats]))[:,1]
        top=cand.index[np.argsort(-sc_all)[:100]]; rec=np.isin(te_p,top).mean()
        rows.append(dict(rep=rep,frac=f,n_train_pos=len(tr_p),auc=auc,recall100=rec))
res=pd.DataFrame(rows); res.to_csv(OUT+"learning_curve.csv",index=False)
summ=res.groupby("frac").agg(n_pos=("n_train_pos","mean"),auc_mean=("auc","mean"),auc_sd=("auc","std"),rec_mean=("recall100","mean"),rec_sd=("recall100","std"))
print(summ.round(3).to_string())
print(f"random recall@100 ≈ {100/(len(F)-0.8*len(P)):.3f}")
# simple single-feature baselines on the same splits (DE-only, axis-only)
for name,col in [("DE-only (de_signed)","de_signed"),("axis-only","axis_rho")]:
    aucs=[];recs=[]
    rng=np.random.default_rng(0)
    for rep in range(R_):
        pidx=rng.permutation(P.index); n_te=max(1,int(round(0.2*len(P)))); te_p=pidx[:n_te]; tr_p_all=pidx[n_te:]
        uidx=rng.permutation(U.index); te_u=uidx[:int(0.2*len(U))]
        te=F.loc[np.concatenate([te_p,te_u])]; aucs.append(roc_auc_score(te.y,te[col]))
        cand=F.drop(index=tr_p_all); top=cand[col].sort_values(ascending=False).index[:100]; recs.append(np.isin(te_p,top).mean())
    print(f"{name:22s} AUC {np.mean(aucs):.3f}±{np.std(aucs):.3f} | recall@100 {np.mean(recs):.3f}±{np.std(recs):.3f}")
# full-data model coefficients
sc=StandardScaler().fit(F[feats]); m=LogisticRegression(C=0.3,max_iter=2000).fit(sc.transform(F[feats]),F.y,sample_weight=F.w*np.where(F.y==1,len(U)/len(P),1.0))
print("\nstandardised coefficients:"); print(pd.Series(m.coef_[0],index=feats).sort_values(ascending=False).round(3).to_string())
