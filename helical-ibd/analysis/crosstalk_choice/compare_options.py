"""Input to Ed's KEEP/DROP cross-talk decision (Hannah, 06:00): what the four candidate shipped lists actually look like.
Owner: Hannah's agent. Descriptive only, nothing feeds the pipeline. Runs Devin's run.py and Ed's Claude's functional_check.analyse READ-ONLY,
in a scratch clone, with scratch outputs.

Options: cross-talk kept / dropped  x  mechanism layer (results/mechanism) off / on.
Per top 100: known clinical targets (production labels), ligand/receptor share, PANTHER classes, F12 composition flags, bucket mix,
KEGG IBD pathway (hsa05321) hits / FDR, number of KEGG pathways with FDR < 0.05 (same test, background = bucket 1), top genes.
Usage: python compare_options.py --clone <scratch clone> --work <scratch dir>
"""
from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).parent


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--clone", required=True); ap.add_argument("--work", required=True)
    a = ap.parse_args(); C, W = Path(a.clone), Path(a.work)
    sys.path.insert(0, str(C / "helical-ibd/analysis"))
    import functional_check as fc
    base_cfg = (C / "helical-ibd/pipeline/config.yaml").read_text()
    opts = {"KEEP cross-talk": (False, False), "KEEP + mechanism": (False, True), "DROP cross-talk": (True, False), "DROP + mechanism": (True, True)}
    sets, pnames = fc.kegg_sets()
    uni = pd.read_csv(C / "helical-ibd/features/universe.csv"); bg = set(uni[uni.bucket == 1].ensembl_id); bucket = dict(zip(uni.ensembl_id, uni.bucket))
    xt = pd.read_csv(C / "helical-ibd/features/crosstalk.csv").set_index("ensembl_id")
    pc = pd.read_csv(C / "helical-ibd/features/protein_class.csv").set_index("ensembl_id")
    cs = pd.read_csv(C / "helical-ibd/results/filter_inputs/composition_share.csv").set_index("ensembl_id")
    lab = set(pd.read_csv(C / "helical-ibd/outputs/labels.csv").ensembl_id)
    rows, tops = [], {}
    for name, (drop, mech) in opts.items():
        d = W / re.sub(r"\W+", "_", name); shutil.rmtree(d, ignore_errors=True); (d / "feat").mkdir(parents=True); (d / "out").mkdir()
        for f in (C / "helical-ibd/features").glob("*.csv"):
            shutil.copy(f, d / "feat")
        if mech:
            for f in (ROOT / "helical-ibd/results/mechanism").glob("*.csv"):
                shutil.copy(f, d / "feat")
        for f in ("labels.csv", "labels_detail.csv"):
            shutil.copy(C / "helical-ibd/outputs" / f, d / "out")
        cfg = re.sub(r"(features_dir:\s*)\S+", rf"\g<1>{d}/feat", base_cfg)
        cfg = re.sub(r"(outputs_dir:\s*)\S+", rf"\g<1>{d}/out", cfg)
        cfg = re.sub(r"(cache_dir:\s*)\S+", r"\g<1>helical-ibd/outputs/cache", cfg)
        if drop:
            cfg = re.sub(r"production_exclude_files:\s*\[([^\]]*)\]", lambda m: f"production_exclude_files: [{m.group(1)}, crosstalk.csv]", cfg)
        (d / "config.yaml").write_text(cfg)
        r = subprocess.run([sys.executable, "helical-ibd/pipeline/run.py", "--config", str(d / "config.yaml")], cwd=C, capture_output=True, text=True)
        log = [l for l in r.stdout.splitlines() if l.startswith(("shipped", "out-of-fold", "top 100", "file importance"))]
        full = pd.read_csv(d / "out/ranking_full.csv")
        top = full[full.get("keep", True) != False].head(100) if "keep" in full else full.head(100)  # noqa: E712
        tops[name] = list(top.symbol)
        e = list(top.ensembl_id)
        df, s = fc.analyse(name, e, bg, sets, pnames)
        lr = sum(1 for x in e if x in xt.index and (xt.at[x, "is_ligand"] > 0 or xt.at[x, "is_receptor"] > 0))
        ncls = int(pc.reindex(e)[[c for c in pc.columns if c.startswith("pc_")]].sum().gt(0).sum())
        b = pd.Series([bucket.get(x, 0) for x in e]).value_counts()
        rows.append({"option": name, "known targets in top 100": sum(x in lab for x in e), "ligand/receptor": lr, "PANTHER classes": ncls,
                     "F12 composition-flagged": int(cs.reindex(e).composition_driven.fillna(0).sum()),
                     "bucket 1/2/3": f"{b.get(1, 0)}/{b.get(2, 0)}/{b.get(3, 0)}",
                     "KEGG IBD hits (of 46)": s["kegg_ibd_hits"], "KEGG IBD FDR": s["kegg_ibd_fdr"], "KEGG pathways FDR<0.05": s["n_pathways_fdr05"],
                     "top enriched pathways": "; ".join(df[df.fdr < 0.05].name.head(6)), "run.py": " | ".join(log[:2])})
        print(name, rows[-1]["known targets in top 100"], lr, ncls, s["kegg_ibd_hits"], s["kegg_ibd_fdr"], s["n_pathways_fdr05"], flush=True)
    R = pd.DataFrame(rows)
    out = ["# Cross-talk KEEP vs DROP: what the shipped top-100 lists look like (input to Ed's decision)", "",
           "*`analysis/crosstalk_choice/compare_options.py`. Current committed pipeline (labels 0.4, Harrish's filters), scratch run, 5 seeds "
           "(run.py default). KEGG test = Ed's Claude's `functional_check.analyse` (background = bucket 1). Descriptive; Devin's 20-seed gate "
           "gives the recall numbers.*", "", "| | " + " | ".join(R.option) + " |", "|---|" + "---|" * len(R)]
    for c in [c for c in R.columns if c not in ("option", "top enriched pathways", "run.py")]:
        out.append(f"| {c} | " + " | ".join(str(v if not isinstance(v, float) else f'{v:.2g}') for v in R[c]) + " |")
    out += ["", "## Top enriched KEGG pathways (FDR < 0.05)", ""] + [f"- **{o}:** {t}" for o, t in zip(R.option, R["top enriched pathways"])]
    out += ["", "## run.py summary lines", ""] + [f"- **{o}:** {t}" for o, t in zip(R.option, R["run.py"])]
    out += ["", "## Top 25 genes", "", "| rank | " + " | ".join(tops) + " |", "|---|" + "---|" * len(tops)]
    for i in range(25):
        out.append(f"| {i + 1} | " + " | ".join(tops[k][i] if i < len(tops[k]) else "" for k in tops) + " |")
    k, dd = set(tops["KEEP cross-talk"]), set(tops["DROP cross-talk"])
    out += ["", f"## Genes only in DROP (vs KEEP): {len(dd - k)}", "", ", ".join(g for g in tops["DROP cross-talk"] if g not in k)]
    (HERE / "crosstalk_options.md").write_text("\n".join(out) + "\n")
    R.to_csv(HERE / "crosstalk_options.csv", index=False)
    print("\n".join(out))


if __name__ == "__main__":
    main()
