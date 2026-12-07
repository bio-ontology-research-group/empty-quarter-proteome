#!/bin/bash
#SBATCH -A k10018
#SBATCH -p shared
#SBATCH -n1
#SBATCH -c8
#SBATCH -t 04:00:00
#SBATCH -J prot-environment-tests
#SBATCH -o /scratch/project/k10018/work/extensions-20261205/proteome/logs/envtests-%j.log
set -euo pipefail
W=/scratch/project/k10018/work/extensions-20261205/proteome
export TMPDIR=$W/tmp SINGULARITY_TMPDIR=$W/tmp SINGULARITY_CACHEDIR=$W/tmp/singularity
export SINGULARITYENV_OPENBLAS_NUM_THREADS=8 SINGULARITYENV_OMP_NUM_THREADS=8 SINGULARITYENV_MKL_NUM_THREADS=8 SINGULARITYENV_PYTHONDONTWRITEBYTECODE=1
module load singularity
# Avoid shared-node process cleanup interfering with long analyses: this script
# may be submitted in a packed workq job; the default is retained for later EC use.
srun --cpu-bind=none -n1 singularity exec -B /scratch,/project /project/k10018/sw/images/eq-annot/colabfold.sif python "$W/code/environment_follow.py" "${1:-environment}"
srun --cpu-bind=none -n1 singularity exec -B /scratch,/project /project/k10018/sw/images/eq-annot/colabfold.sif python "$W/code/acidic_traits.py" "${1:-environment}"
