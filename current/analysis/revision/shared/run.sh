#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1
export TMPDIR="${TMPDIR:-$HOME/tmp}"
mkdir -p "$TMPDIR"
g++ -O3 -std=c++17 -fopenmp -fPIC -shared -ffp-contract=off sparse_rlm.cpp -o sparse_rlm.so
python3 index_edges.py
while read -r n share i; do python3 shared_run.py "$n" "$share" "$i"; done <grid.tsv
python3 summarize_shared.py
python3 verify_shared.py
python3 recount.py
python3 publish.py
