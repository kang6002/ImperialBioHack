#!/usr/bin/env bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
out=${1:?Usage: run_layers.sh EXPERIMENT_DIRECTORY}
python=${PYTHON:-python}
mkdir -p "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
"$python" "$here/directional.py" --mapped-edges "$here/reference/mapped_edges.csv.gz" --out "$out"
"$python" "$here/components.py" biology --out "$out" & bio=$!
"$python" "$here/components.py" protein --out "$out" & pc=$!
"$python" "$here/components.py" directional --out "$out" --directional "$out/directional.csv" & directed=$!
failed=0
for pid in "$bio" "$pc" "$directed"; do wait "$pid" || failed=1; done
if ((failed)); then exit 1; fi
"$python" "$here/compare.py" --out "$out"
