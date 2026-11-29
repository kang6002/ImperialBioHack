#!/usr/bin/env bash
# Post-regeneration checks (Hannah's 08:00-08:30 tasks, HANDOFF §5). Owner: Hannah. One command:
#   bash helical-ibd/pipeline/features_build/post_regen_checks.sh <python> <fresh-clone-dir> <atlas.h5ad>
# 1) fresh-clone reproducibility of the WHOLE pipeline: pull the clone, rebuild Hannah's features from the atlas, run run.py,
#    and compare outputs/top_100.csv (and ranking_full.csv) with the committed ones;
# 2) rerun the figures and list comparisons on the final outputs (in THIS repo; commit separately).
set -euo pipefail
PY=${1:?python}; CLONE=${2:?clone dir}; ATLAS=${3:?atlas path}
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
echo "== [1] fresh clone at $(cd "$REPO" && git rev-parse --short origin/main)"
if [ ! -d "$CLONE/.git" ]; then git clone -q https://github.com/kang6002/ImperialBioHack.git "$CLONE"; fi
cd "$CLONE" && git checkout -q -- . && git clean -qfd helical-ibd/outputs && git pull -q --rebase
echo "clone HEAD: $(git log --oneline -1)"
mkdir -p data && ln -sf "$ATLAS" data/IBDverse_TI_atlas_300k_cells.h5ad
[ -f data/label_profiles.npz ] || "$PY" -c "import sys; sys.path.insert(0,'archive/v1/helical-ibd/analysis'); import profiles; profiles.load('data/IBDverse_TI_atlas_300k_cells.h5ad','data/label_profiles.npz')"
"$PY" helical-ibd/pipeline/features_build/atlas_expression.py --profiles data/label_profiles.npz --out-dir helical-ibd/features >/dev/null
"$PY" helical-ibd/pipeline/features_build/geneformer_gene_embedding.py >/dev/null
"$PY" helical-ibd/pipeline/features_build/composition_share.py --profiles data/label_profiles.npz >/dev/null
echo "Hannah's features vs committed:"; git status -s helical-ibd/features helical-ibd/results/filter_inputs | sed 's/^/  CHANGED: /' || true
cp helical-ibd/outputs/top_100.csv /tmp/committed_top_100.csv; cp helical-ibd/outputs/ranking_full.csv /tmp/committed_ranking_full.csv
rm -f helical-ibd/outputs/top_100.csv   # so a crashed run can never be mistaken for a reproduced one
if ! "$PY" helical-ibd/pipeline/run.py --config helical-ibd/pipeline/config.yaml > /tmp/run_py.log 2>&1; then
  echo "RESULT: run.py FAILED -> FAIL"; tail -5 /tmp/run_py.log; exit 1; fi
grep -E "^(shipped|out-of-fold|top 100|example)" /tmp/run_py.log || true
if cmp -s helical-ibd/outputs/top_100.csv /tmp/committed_top_100.csv; then echo "RESULT: top_100.csv IDENTICAL -> PASS"; else
  echo "RESULT: top_100.csv DIFFERS"; "$PY" - <<'EOF'
import pandas as pd
a=pd.read_csv('/tmp/committed_top_100.csv'); b=pd.read_csv('helical-ibd/outputs/top_100.csv')
ga, gb = list(a.iloc[:,1]), list(b.iloc[:,1])
print(f"  shared genes {len(set(ga)&set(gb))}/100; same order in first 20: {ga[:20]==gb[:20]}; first diff at rank", next((i+1 for i,(x,y) in enumerate(zip(ga,gb)) if x!=y), None))
EOF
fi
echo "== [2] figures + comparisons on final outputs (this repo)"
cd "$REPO"
"$PY" helical-ibd/pipeline/features_build/make_figures.py
"$PY" helical-ibd/pipeline/features_build/compare_v1_v2.py >/dev/null && echo "wrote results/v1_vs_v2_comparison.md"
"$PY" helical-ibd/pipeline/features_build/compare_lists.py --label "FINAL shipped list" >/dev/null && echo "wrote results/list_comparison.md"
echo "done. Review, then commit results/figures, results/*comparison*.md and post PASS/FAIL in STATUS."
