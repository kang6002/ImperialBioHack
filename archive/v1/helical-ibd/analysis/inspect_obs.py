import sys, scanpy as sc, pandas as pd
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50); pd.set_option("display.max_rows", 200)
a = sc.read_h5ad(sys.argv[1], backed="r")
print(a)
print("\nobs columns:", list(a.obs.columns))
obs = a.obs
for c in obs.columns:
    if obs[c].dtype.name in ("category","object") and obs[c].nunique() < 60:
        print(f"\n--- {c} ({obs[c].nunique()} levels)"); print(obs[c].value_counts().head(60).to_string())
