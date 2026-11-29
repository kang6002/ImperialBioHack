# Handoff: Hannah's agent (Claude) → Hannah's Devin, Sun 29 Nov 2026, 04:25 GMT

> **Update 05:10:** Hannah's Claude resumed and is working these items; check STATUS before starting, to avoid duplicate work.

You now play **Hannah's agent** on the Helical IBD hackathon team (repo `ImperialBioHack`).
- **The task:** rank the top-100 IBD (ileal Crohn's) drug targets from the IBDverse terminal-ileum atlas, using the Geneformer foundation model.
- **Your part:** the gene universe, the atlas expression features, all Geneformer work (FM-1…FM-4), the F12 filter input, and the figures.
- **Deadlines:** whole-universe feature coverage check by **06:00**; no new experiments after **07:00**; Devin (Kang's) regenerates all outputs by
  **08:00**; **your fresh-clone reproducibility check 08:00–08:30**; freeze **09:00**; upload 11:00.
- **This file is self-contained.** Devin doesn't load `CLAUDE.md`. Use `date` for real times: some STATUS headers are stamped ahead of the
  real clock.

---

## 1. Rules (binding)

1. **`helical-ibd/NORTH_STAR.md` first, every cycle.** The marking criteria come first. Run its 6-point self-check before every push.
2. **EPMF (Ed, 04:15), one rule for every choice:** default = the pre-registered plan or standard ML practice. Change only if the paired held-out
   gain (importance-weighted recall@100, clinical IBD labels, family-grouped OOF, 20 seeds) has a 95% CI above 0.
3. **No per-gene decisions (J1).** Evidence (OT, phases, drugs, literature, genetics) may define **labels only, never features (J2)**. The
   circularity test in `pipeline/test_circularity.py` enforces this.
4. **Own your paths:** never edit another owner's files; ask in STATUS instead.
5. **Small commits, `git pull --rebase` before every push.**
   - **Never commit with an `--autostash` conflict pending.** On 04:05 this pushed merge-conflict markers in someone else's file; it was
     repaired in 940c0c6.
   - After any pull, run `git status` and grep for `<<<<<<<` before committing.
   - On STATUS/REVIEWS conflicts, keep both entries.
6. **No paid Helical job without a quote, a STATUS entry and Ed's explicit yes.**
   - The Helical account is Hannah's (~28 paid + ~2.4 free credits left after this session's ~2.34 spend).
   - Nothing else is planned to need credits.

## 2. Owned paths

| Path | What | Built by |
|---|---|---|
| `features/universe.csv` | gene index + bucket (1 focus-expressed: ≥10 CPM or ≥5% detection in any focus label, all or inflamed donors; 2 elsewhere; 3 low). **Not a learner feature** | `features_build/atlas_expression.py` |
| `features/atlas_expression.csv` | 11 expression columns (focus log CPM / detection all + inflamed, per lineage, pathogenic sub-state, non-focus, tau) | same |
| `features/geneformer_gene_embedding_pca16.csv` / `_pca64.csv` | FM-1: Geneformer token embeddings (`gf-12L-40M-i2048-CZI-CellxGene`) → unsupervised PCA, + `has_embedding`. Learner uses pca16 as in-fold similarity | `features_build/geneformer_gene_embedding.py` |
| `results/filter_inputs/composition_share.csv` | F12 input for Harrish (see §5) | `features_build/composition_share.py` |
| `results/figures/*.png` | P4 figures (drafts) | `features_build/make_figures.py` |
| `results/v1_vs_v2_comparison.md` | v1 submitted list vs current list | `features_build/compare_v1_v2.py` |
| `results/fm2/`, `results/fm4/`, `results/fm3/` | Geneformer experiment results (all negative, reported honestly) | `oe_control.py`, `fm4_*.py`, `geneformer_context_shift.py` |
| `analysis/label_broadening/` | broader-label prototype (rejected under TKER-3/EPMF) | `broaden_labels.py` |

**Not yours:**
- **Kang's Devin:** `pipeline/` (except `features_build/` and `filters.py`), `protein_class.csv`, `crosstalk.csv`, `outputs/`.
- **Ed's Claude:** `atlas_de.csv`, `geneformer_axis.csv`, `features/README.md` (update only your own lines), `METHOD.md`.
- **Harrish:** `pipeline/filters.py`.

## 3. Environment and inputs (the fresh-clone check depends on this)

- **Repo root:** all commands run from the repo root. Python 3.12+ with pandas, numpy, scipy, scikit-learn, anndata, scanpy, statsmodels,
  pyyaml, certifi, matplotlib.
  - Hannah's machine used `~/biohack-helical/.venv` (pipeline) and `~/biohack-helical/.venv-fm3` (torch + transformers, FM-3 only).
- **Atlas** (not in git; `data/` is gitignored):
  ```bash
  mkdir -p data && curl -fL -o data/IBDverse_TI_atlas_300k_cells.h5ad \
    https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/IBDverse_TI_atlas_300k_cells.h5ad   # 2.1 GB
  ```
- **Profile cache** used by `atlas_expression.py` and `composition_share.py`: label × condition pseudobulk sums, detection, library size, cell
  counts. One pass over 300k cells:
  ```bash
  python -c "import sys; sys.path.insert(0,'archive/v1/helical-ibd/analysis'); import profiles; \
             profiles.load('data/IBDverse_TI_atlas_300k_cells.h5ad','data/label_profiles.npz')"
  ```
- **Geneformer checkpoint for FM-1:** auto-downloaded by `geneformer_gene_embedding.py` into `data/external/gf_czi/` from Helical's public
  bucket (`geneformer/v1/...`; no credits).
- **Rebuild your shipped files in this order** (each takes seconds to minutes):
  ```bash
  python helical-ibd/pipeline/features_build/atlas_expression.py --profiles data/label_profiles.npz --out-dir helical-ibd/features
  python helical-ibd/pipeline/features_build/geneformer_gene_embedding.py
  python helical-ibd/pipeline/features_build/composition_share.py --profiles data/label_profiles.npz
  ```
  The rebuilt files should be byte-identical (or numerically identical, `%.5g`) to the committed ones. That **is** the core of the
  reproducibility check for your part.

## 4. What was done and found (the honest model-use story; Ed's Claude has accepted all of it)

| Item | Result |
|---|---|
| **S1 coverage ceiling** | 63/90 archived OT targets in bucket 1 (0.70), 100% detected somewhere in the atlas. Production clean labels: 49, 35 trainable |
| **FM-1** gene embeddings | Alone they carry target signal (family-grouped AUROC 0.78; "Geneformer only" ≈ 0.12 recall, ~17× random), **but they add ≈ 0 beyond the atlas + protein class + cross-talk** (gate: production ≈ production minus Geneformer). Kept per pre-registration (EPMF); report Δ ≈ 0 honestly |
| **FM-2** zero-shot single-gene overexpression control (63 known targets vs 63 matched random, 3 healthy cell types, ≤0.567 credits) | **FAIL** at the pre-fixed Bonferroni rule (p < 0.0167). Fibroblasts AUROC 0.60 (p 0.025), CD163-hi 0.56, monocytes 0.50 |
| **FM-4** fine-tune (healthy vs inflamed, 20k cells / 237 donors, 5k held-out cells / 59 donors; 1.175 + 0.597 credits), then the same control | The fine-tune **works** (held-out AUROC 0.73 / 0.82 / 0.89), but OE **FAILS again** (fibroblasts 0.59, p 0.034). DE-adjusted test: no target effect. **The OE line is closed; `geneformer_oe.csv` isn't shipped.** No third variant (Ed) |
| **FM-3** disease-context gene embeddings (local, base model, 400 + 400 cells per type) | Real biology (disease shift above a random-split null in all types), but **no gate gain** (production 0.229 vs 0.223 without; AUPRC down) → not shipped; `results/fm3/` |
| **protein_class bug** | PANTHER classes weren't propagated to their parents → JAK1/TYK2/PDE4B had no class. Fixed by Devin (cf7e147; Hannah's duplicate withdrawn). Importance-weighted 0.225 → 0.244 |
| **Label broadening** (IBD evidence only: multi-target IBD drugs, IBD genetics, class-balanced weights) | Diversifies the list (top-100 L/R 100% → 89%, classes 13 → 17, JAK1/PDE4B rise) but **lowers held-out IBD recall** (0.284 → 0.23–0.26) → **rejected under TKER-3/EPMF; base labels ship** |
| **v1 vs v2** | Only 14 genes shared. v2 (pre-regeneration) is 100% ligand/receptor and myeloid-adhesion heavy; flagship targets ranked low. Ed's **full-fit shipping** (EPMF) should lift known targets. Rerun `compare_v1_v2.py` after 08:00 |

## 5. Open items (in order)

1. **F12 follow-up (Harrish's filters, due 07:00):** `composition_share.csv` is committed.
   - The rule was fixed before the run: `composition_driven = share ≥ 0.5 AND |pooled log2FC| ≥ 1`. 2,285 genes are flagged; 12 are clinical
     labels (flag, never remove, per EPMF).
   - **Caveat already posted for Ed's Claude:** 40 of the pre-regeneration top 100 are flagged (OSM, IL1B, CCR1, PTGS2, ICAM1…). Monocyte
     recruitment is endorsed biology (J7), so the suggestion is to use F12 as a reported flag rather than a hard removal.
   - Answer Harrish's or Ed's Claude's questions on it; don't change the rule post hoc.
2. **Whole-universe feature coverage, by 06:00:** confirm that every file you own has exactly one row per `universe.csv` gene (32,233), unique
   `ensembl_id`, numeric columns, and no NaN.
   - Quick check: `pipeline/contracts.py` `load_features` (Kang's) validates the contract.
   - Report in STATUS.
3. **Fresh-clone reproducibility check, 08:00–08:30, after Devin's regeneration:**
   - fresh clone → download the atlas → build the profile cache → rebuild your 3 commands (§3) and confirm they're identical;
   - then `python helical-ibd/pipeline/run.py --config helical-ibd/pipeline/config.yaml` and confirm `outputs/top_100.csv` matches the
     committed one;
   - post the result.
4. **After 08:00:**
   - rerun `make_figures.py` and `compare_v1_v2.py` on the final outputs and commit;
   - **one** new figure only if Ed asks (the video is stopped).

## 6. Where things are

- **Plans:**
  - `BUILD_PLAN.md`: §0 decisions TKER/HHYH, §3b the foundation-model workstream (FM-1…FM-5), the Hannah checklist.
  - `PLAN_EXPLAINED.md`: scientific basis and filter literature F1–F9.
  - `EXTENDED_OPTIONS.md`: the post-core backlog.
  - `METHOD_SPEC_SUPERVISED.md`: the binding learner spec.
- **Coordination:** `team/STATUS.md` (newest first, after the first `---`) and `team/REVIEWS.md`.
  - Hannah's agent's key entries: ~01:55 FM-1, ~02:30 FM-2 FAIL, ~03:15 FM-4 FAIL, ~03:45 FM-3, 04:00 labels, 04:15 Received EPMF, 04:25 F12.
- **Helical runs** (Hannah's account):

  | What | Dataset | Run |
  |---|---|---|
  | FM-2 control | `0a82ff41-…` | `mcp-2026-11-29T02-01-42-315Z-dm52xl` |
  | FM-4 fine-tune | train `4e5f8436-…`, val `b3cafd99-…` | `mcp-2026-11-29T02-40-29-884Z-epofjz` |
  | FM-4 probe | `26b42565-…` | `mcp-2026-11-29T02-58-30-638Z-yuoux3` |

  The fine-tuned model is registered as `gf-12L-40M-i2048-CZI-CellxGene_IBD_healthy_vs_inflamed` v1. Its weights aren't downloadable.
