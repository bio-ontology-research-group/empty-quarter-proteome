#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=3 PYTHONDONTWRITEBYTECODE=1
export TMPDIR="${TMPDIR:-$HOME/tmp}"
mkdir -p "$TMPDIR" revision/null/logs
g++ -O3 -std=c++17 -fopenmp -fPIC -shared -ffp-contract=off revision/null/sparse_rlm.cpp -o revision/null/sparse_rlm.so
python3 revision/batch/refit.py
OMP_NUM_THREADS=1 python3 revision/batch/robust.py
python3 revision/batch/full_robust.py
OMP_NUM_THREADS=1 python3 revision/batch/compare.py
python3 revision/null/analysis.py --cache
for i in {1..10}; do
 python3 revision/null/prepare.py "$i"
 for k in RS RD DS km; do
  python3 revision/null/analysis.py --replicate "$i" --contrast "$k"
 done
done
python3 revision/full_check.py revision/null/results
python3 revision/null/stability.py
python3 revision/null/summary.py
python3 revision/transect/transect_refit.py
python3 revision/transect/verify.py
python3 revision/biology/rebuild_biology.py --extract
