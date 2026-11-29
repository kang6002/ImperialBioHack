import numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, average_precision_score
L="helical-ibd/results/prototype/"
F=pd.read_csv(L+"features_ext.csv",index_col=0).replace([np.inf,-np.inf],0).fillna(0)
F["coexpr_degree"]=F.coexpr_degree.clip(lower=0)
base=["log_focus_cpm","specificity","de_signed","de_log2fc","de_replicated","de_signed_inflam_states","de_signed_uninflamed","axis_rho","axis_rho_cd"]
G={"A protein class+location+ubiquity":[c for c in F.columns if c.startswith(("cls_","loc_","ubiq_"))],
   "B cross-talk":["is_ligand","is_receptor","partner_focus_logcpm","partner_up"],
   "C upstream driver":["driver_score","n_downstream"],
   "D donor consistency":["donor_consistency"],
   "E co-expression centrality":["coexpr_degree"]}
sets={"base (9)":base}; sets.update({f"base + {k}":base+v for k,v in G.items()}); sets["ALL (base + A-E)"]=base+sum(G.values(),[])
P=F[F.y==1]; U=F[F.y==0]; R=30
def run(feats):
    rng=np.random.default_rng(0); out=[]
    for rep in range(R):
        pidx=rng.permutation(P.index); n_te=int(round(0.2*len(P))); te_p=pidx[:n_te]; tr_p=pidx[n_te:]
        uidx=rng.permutation(U.index); te_u=uidx[:int(0.2*len(U))]; tr_u=uidx[int(0.2*len(U)):]
        tr=F.loc[np.concatenate([tr_p,tr_u])]; sc=StandardScaler().fit(tr[feats])
        m=LogisticRegression(C=0.3,max_iter=3000).fit(sc.transform(tr[feats]),tr.y,sample_weight=tr.w*np.where(tr.y==1,len(tr_u)/len(tr_p),1.0))
        te=F.loc[np.concatenate([te_p,te_u])]; p=m.predict_proba(sc.transform(te[feats]))[:,1]
        cand=F.drop(index=tr_p); s=m.predict_proba(sc.transform(cand[feats]))[:,1]; order=cand.index[np.argsort(-s)]
        # importance-weighted recall: approved=3, ph3=2, ph2=1 (proxy for "ranking quality" on important targets)
        w=F.w.reindex(te_p)
        out.append(dict(auc=roc_auc_score(te.y,p),ap=average_precision_score(te.y,p),
                        r100=np.isin(te_p,order[:100]).mean(),r500=np.isin(te_p,order[:500]).mean(),
                        wr100=(w[np.isin(te_p,order[:100])].sum()/w.sum())))
    return pd.DataFrame(out)
res={k:run(v) for k,v in sets.items()}
b=res["base (9)"]
rows=[]
for k,d in res.items():
    rows.append(dict(model=k,n_feat=len(sets[k]),AUROC=f"{d.auc.mean():.3f}±{d.auc.std():.3f}",dAUC_vs_base=f"{(d.auc-b.auc).mean():+.3f} (better in {(d.auc>b.auc).mean():.0%})",
                     recall100=f"{d.r100.mean():.3f}",recall500=f"{d.r500.mean():.3f}",wRecall100=f"{d.wr100.mean():.3f}",AP=f"{d.ap.mean():.4f}"))
print(pd.DataFrame(rows).to_string(index=False))
print(f"\nrandom: AUROC 0.5, recall@100 ≈ {100/len(F):.3f}, recall@500 ≈ {500/len(F):.3f}, AP ≈ {len(P)/len(F):.4f}")
allf=sets["ALL (base + A-E)"]; sc=StandardScaler().fit(F[allf])
m=LogisticRegression(C=0.3,max_iter=3000).fit(sc.transform(F[allf]),F.y,sample_weight=F.w*np.where(F.y==1,len(U)/len(P),1.0))
print("\nALL-model standardised coefficients (top/bottom):"); co=pd.Series(m.coef_[0],index=allf).sort_values(ascending=False)
print(co.head(10).round(3).to_string()); print("..."); print(co.tail(6).round(3).to_string())

print("\n=== control: how much is generic 'druggable protein' vs our data? ===")
A=G["A protein class+location+ubiquity"]; data_only=base+G["B cross-talk"]+G["C upstream driver"]+G["D donor consistency"]+G["E co-expression centrality"]
for k,v in {"A only (no atlas/Geneformer data)":A,"data only (base+B+C+D+E, no A)":data_only,"ALL":base+sum(G.values(),[]),"ALL minus Geneformer axis":[c for c in base+sum(G.values(),[]) if not c.startswith("axis_")]}.items():
    d=run(v); print(f"{k:40s} AUROC {d.auc.mean():.3f}±{d.auc.std():.3f} | recall@100 {d.r100.mean():.3f} | wRecall@100 {d.wr100.mean():.3f} | recall@500 {d.r500.mean():.3f}")
