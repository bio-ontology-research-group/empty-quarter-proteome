#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=eq-siteboot
#SBATCH --nodes=1
#SBATCH --cpus-per-task=192
#SBATCH --time=08:00:00
#SBATCH --output=%x-%j.out
# Resampling of sites (site_resample.py): draw 0 (all sites), 1-100 (sites with replacement), 101-200 (blocks of six
# neighbouring sites), 301-303 (pseudocount and detection variants) and 311-315 (one campaign left out), 56 in
# parallel; then site_resample_collect.py writes siteboot_by_family.tsv.gz and the summary that marker_summaries.py
# turns into results/site_resample_intervals.tsv.
# Environment variables (required):
#   WORK  writable folder; IN=$WORK/in must hold sample_by_mag_coverm_relative_abundance.npz, design.tsv,
#         mag_index.tsv and the six test inputs, plus habitat_markers.py and tree_markers.py
#   PY    Python 3 with numpy, scipy, pandas, biopython
#   CODE  this folder (sorting_draft/)
# Run on Shaheen 23 Nov 2026 (209 draws) as: sbatch --export=ALL,WORK=<scratch dir>,PY=<python>,CODE=<dir> site_resample.sbatch
set -uo pipefail
: "${WORK:?set WORK}" "${PY:?set PY}" "${CODE:?set CODE}"
cd "$WORK"; mkdir -p out logs
export OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 MKL_NUM_THREADS=3
(seq 0 200; echo 301 302 303 311 312 313 314 315 | tr ' ' '\n') | xargs -P 56 -I{} sh -c "[ -s out/d\$(printf %03d {})/tree.tsv.gz ] || $PY $CODE/site_resample.py in out {} > logs/d{}.log 2>&1"
ls out/*/tree.tsv.gz | wc -l
$PY $CODE/site_resample_collect.py out 2>&1 | grep -v -e RuntimeWarning -e '^  o = np.any' > site_resample_summary.txt; cat site_resample_summary.txt
