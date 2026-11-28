import sys, scanpy as sc, pandas as pd
pd.set_option("display.width", 250)
a = sc.read_h5ad(sys.argv[1], backed="r"); o = a.obs
m = o["label"].astype(str).str.contains(r"^(Fibroblast|Macrophage|Monocyte)", regex=True)
t = pd.crosstab(o.loc[m,"label"].astype(str), o.loc[m,"condition"], margins=True, margins_name="Total")
print(t.to_string())
print("\nindividuals per condition:"); print(o.groupby("condition", observed=True)["individual_id"].nunique().to_string())
print("\nX dtype/sample:", a.X.dtype if hasattr(a.X,'dtype') else type(a.X))
