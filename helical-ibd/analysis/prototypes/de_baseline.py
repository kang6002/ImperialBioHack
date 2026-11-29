import warnings; warnings.filterwarnings("ignore")
import re, numpy as np, pandas as pd, scipy.sparse as sp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference
D="data/processed/"; OUT="helical-ibd/results/prototype/"
obs=pd.read_csv(D+"pb_obs.csv",index_col=0); genes=pd.read_csv(D+"genes.csv"); C=sp.load_npz(D+"pb_counts.npz").tocsr()
FOCUS=["Fibroblasts","Macrophages CD163-lo","Macrophages CD163-hi","Macrophages ITGA4+","Macrophages CCL3/4+ CXCL9/10+","Monocytes S100A8/9+","Monocytes SOD2+"]
m=obs.group.isin(FOCUS).values; o=obs[m]; M=C[np.where(m)[0]]
codes,donors=pd.factorize(o.individual_id)
A=sp.csr_matrix((np.ones(len(codes)),(codes,np.arange(len(codes)))),shape=(len(donors),len(codes)))
X=np.asarray((A@M).todense()).round().astype(int)
meta=o.drop_duplicates("individual_id").set_index("individual_id").loc[donors,["condition","sex","age_binned_10","cohort"]].copy()
meta["n_cells"]=np.bincount(codes,weights=o.n_cells.values)
keep=(meta.condition.isin(["Healthy","CD_inflamed"])&(meta.n_cells>=10)).values
X=X[keep]; meta=meta[keep]
print("donors:",meta.condition.value_counts().to_dict(),"| median focus cells/donor:",int(meta.n_cells.median()))
sym=genes.symbol.values; ens=genes.gene_ids.values
tech=np.array([bool(re.match(r"^(MT-|RP[LS]\d)",s)) for s in sym])
minG=meta.condition.value_counts().min()
expr=((X>=10).sum(0)>=minG)&~tech
df=pd.DataFrame(X[:,expr],index=meta.index.astype(str),columns=ens[expr])
md=meta.copy(); md.index=df.index
md["condition"]=pd.Categorical(md.condition,["Healthy","CD_inflamed"]); md["age"]=md.age_binned_10.astype(float)
dds=DeseqDataSet(counts=df,metadata=md[["condition","sex","age","cohort"]],design="~cohort+sex+age+condition",inference=DefaultInference(n_cpus=4),quiet=True)
dds.deseq2()
st=DeseqStats(dds,contrast=["condition","CD_inflamed","Healthy"],inference=DefaultInference(n_cpus=4),quiet=True); st.summary()
r=st.results_df.copy(); r.insert(0,"symbol",pd.Series(sym,index=ens).reindex(r.index).values); r.index.name="ensembl_id"
r.to_csv(OUT+"de_focus_pooled_inflamed_vs_healthy.csv")
up=r[(r.padj<0.05)&(r.log2FoldChange>=1)].sort_values("padj")
print("genes tested:",len(r),"| padj<0.05:",int((r.padj<0.05).sum()),"| up & log2FC>=1:",len(up))
top=up.head(100).reset_index(); top.insert(0,"rank",range(1,len(top)+1))
top[["rank","symbol","ensembl_id","log2FoldChange","padj","baseMean"]].to_csv(OUT+"top100_de_baseline.csv",index=False)
print(top[["rank","symbol","log2FoldChange","padj"]].to_string(index=False))
