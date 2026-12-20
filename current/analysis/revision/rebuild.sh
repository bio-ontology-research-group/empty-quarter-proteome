#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR="${TMPDIR:-$HOME/tmp}"
mkdir -p "$TMPDIR"
for script in annotations/reconcile context/build_context annotations/{analyze,revote,calibrate,publish} convergence environment/{environment,phylogenetic,trait_spatial_check,conductivity,qaidam} paired benchmarks/{reconcile,provenance,pair_baseline,calibration_summary} independent; do
    python3 revision/"$script".py
done
python3 revision/benchmarks/precision.py --sparse
python3 revision/fitness/refit.py revision/annotations/fitness_annotation_map.tsv.gz
python3 revision/fitness/check_fit.py revision/annotations/fitness_annotation_map.tsv.gz
python3 revision/products/audit_products.py --extract-from .
python3 revision/products/verify.py
python3 revision/biology/rebuild_biology.py --extract
python3 revision/transect/verify.py
python3 revision/integration.py
