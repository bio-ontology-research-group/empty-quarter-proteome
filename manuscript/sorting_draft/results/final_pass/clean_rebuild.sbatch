#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --time=00:40:00
#SBATCH --job-name=proteome-final-clean
#SBATCH --output=/scratch/project/k10018/work/revision-20261205/proteome-final/clean-%j.log
[ -n "${EQ_ENVS_MOUNTED:-}" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
set -euo pipefail
W=/scratch/project/k10018/work/revision-20261205/proteome-final
export TMPDIR="$W/work" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$W/work/mpl"
PY=/project/k10018/sw/envs/mapping/bin/python
BUILD="$W/clean-clone-$SLURM_JOB_ID"
git clone --no-hardlinks --no-checkout "$W/package" "$BUILD"
cd "$BUILD"
git fetch "$W/final.bundle" HEAD
git checkout --detach FETCH_HEAD
git rev-parse HEAD
( cd manuscript/sorting_draft/inputs && sha256sum --check SHA256SUMS ) > "$W/input-checks-$SLURM_JOB_ID.log"
sha256sum manuscript/figures/sorting/*.png manuscript/figures/fig_dark_credibility_reframed.png manuscript/sorting_draft/results/generated/*_rows.tex manuscript/sorting_draft/results/effects/*.tsv manuscript/sorting_draft/results/power_alleles_by_comparison.tsv manuscript/sorting_draft/results/generated/manuscript_numbers.json manuscript/sorting_draft/results/generated/manuscript_numbers.tex manuscript/sorting_draft/results/batch_preferences_batch.tsv manuscript/sorting_draft/results/batch_variance_visit_batch.tsv manuscript/sorting_draft/results/overview/catalogue_counts.tsv > "$W/outputs-before-$SLURM_JOB_ID.sha256"
make clean
test -f manuscript/sorting_draft/results/overview/catalogue_counts.tsv
make analyses PYTHON="$PY"
sha256sum --check "$W/outputs-before-$SLURM_JOB_ID.sha256"
$PY reproducibility/darkmatter/check_round7_registered.py
$PY -m pytest -q reproducibility/reframed_20261108/science_20261108_provisional/tests/test_science_20261108.py
echo CLEAN_CLONE_REBUILD_PASSED
