#!/usr/bin/env bash
# Re-run the pipeline in a temporary copy and compare the ranked list with the committed one.
#   bash helical-ibd/pipeline/check_reproducibility.sh [python]
# Use the versions in pipeline/requirements.txt (Python 3.10); other versions can change the ranking.
set -euo pipefail
PY=${1:-python}
REPO=$(cd "$(dirname "$0")/../.." && pwd)
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
cp -R "$REPO/helical-ibd" "$TMP/helical-ibd"
if [ -d "$REPO/data/external" ]; then mkdir -p "$TMP/data" && cp -R "$REPO/data/external" "$TMP/data/external"; fi
cd "$TMP"
rm helical-ibd/outputs/top_100.csv   # so a failed run can't be mistaken for a reproduced one
"$PY" helical-ibd/pipeline/run.py --config helical-ibd/pipeline/config.yaml
if cmp -s helical-ibd/outputs/top_100.csv "$REPO/helical-ibd/outputs/top_100.csv"; then
  echo "PASS: top_100.csv is identical"
else
  echo "FAIL: top_100.csv differs"; exit 1
fi
