"""Are well-established Crohn's / IBD genes up-regulated in the focus cells? Reads the DE files only (A1 primary +
exploratory) and the data-only rank. Output: results/known_ibd_genes_check.csv (gene x label, long format).
Gene list: classic IBD GWAS / monogenic / mechanism genes, curated for this check (not used in any score)."""
import re, sys
from pathlib import Path
import pandas as pd

GENES = ["NOD2", "ATG16L1", "IRGM", "LRRK2", "CARD9", "RIPK2", "LACC1", "IL23R", "IL12B", "IL23A", "TNFSF15", "TNF",
         "PTPN22", "PTPN2", "JAK2", "STAT3", "TYK2", "IRF5", "IL10", "IL10RA", "IL10RB", "SMAD3", "CCR6", "IL18RAP",
         "IL1R1", "IL1B", "OSM", "OSMR", "IL6", "NFKB1", "TNFAIP3", "REL", "CYLD", "ERAP2", "PTGER4", "MST1", "XBP1"]
LABELS = {"Fibroblasts": "", "Macrophages CD163-hi": "", "Macrophages CD163-lo": "", "Macrophages ITGA4+": "",
          "Macrophages CCL3/4+ CXCL9/10+": "exploratory/", "Monocytes S100A8/9+": "exploratory/", "Monocytes SOD2+": "exploratory/"}
R = Path(sys.argv[1] if len(sys.argv) > 1 else "results")
slug = lambda s: re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")
rows = []
for lab, sub in LABELS.items():
    d = pd.read_csv(R / "de" / f"{sub}de_{slug(lab)}_inflamed_vs_healthy.csv")
    d = d[d.atlas_symbol.isin(GENES)]
    for _, r in d.iterrows():
        rows.append({"gene": r.atlas_symbol, "ensembl_id": r.ensembl_id, "label": lab, "tier": "exploratory" if sub else "primary",
                     "log2FC": r.log2FC, "padj": r.padj, "replicated": r.replicated, "baseMean": r.baseMean})
L = pd.DataFrame(rows)
dr = pd.read_csv(R / "data_only_rank.csv").set_index("symbol")["data_rank"]
L["data_rank"] = L.gene.map(dr)
L["call"] = "flat"
L.loc[(L.padj < 0.05) & (L.log2FC > 0), "call"] = "UP"
L.loc[(L.padj < 0.05) & (L.log2FC < 0), "call"] = "down"
L.sort_values(["gene", "label"]).to_csv(R / "known_ibd_genes_check.csv", index=False)
fmt = lambda r: f"{r.log2FC:+.2f}{'*' if r.padj < 0.05 else ''}{'r' if str(r.replicated) == 'True' and r.padj < 0.05 else ''}"
W = L.assign(v=L.apply(fmt, axis=1)).pivot_table(index="gene", columns="label", values="v", aggfunc="first")
W = W.reindex(index=[g for g in GENES if g in W.index], columns=list(LABELS))
W.columns = ["Fibro", "CD163hi", "CD163lo", "ITGA4", "CXCL9/10*", "S100A8/9*", "SOD2*"]
W["data_rank"] = W.index.map(dr)
pd.set_option("display.width", 250)
print("log2FC inflamed vs healthy; * padj<0.05, r replicated; blank = not tested (too lowly expressed); *-columns exploratory")
print(W.astype(object).fillna("").to_string())
print("\nnot tested in any focus label:", ", ".join(sorted(set(GENES) - set(L.gene))))
s = L[L.tier == "primary"].groupby("gene").call.agg(lambda c: "UP" if "UP" in set(c) else ("down" if "down" in set(c) else "flat"))
print("primary-label calls:", s.value_counts().to_dict(), "| UP:", ", ".join(s[s == "UP"].index))
