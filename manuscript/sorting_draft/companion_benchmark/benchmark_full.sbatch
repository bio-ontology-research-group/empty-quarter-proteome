#!/bin/bash
#SBATCH -A k10018
#SBATCH -p workq
#SBATCH -N1
#SBATCH -n1
#SBATCH -c192
#SBATCH --hint=nomultithread
#SBATCH -t 24:00:00
#SBATCH -J prot-benchmark-full
#SBATCH -o /scratch/project/k10018/work/extensions-20261205/proteome/logs/benchmark-full-%A-%a.log
set -euo pipefail
W=/scratch/project/k10018/work/extensions-20261205/proteome
export TMPDIR=$W/tmp SINGULARITY_TMPDIR=$W/tmp SINGULARITY_CACHEDIR=$W/tmp/singularity
export SINGULARITYENV_OPENBLAS_NUM_THREADS=1 SINGULARITYENV_OMP_NUM_THREADS=1 SINGULARITYENV_MKL_NUM_THREADS=1 SINGULARITYENV_PYTHONUNBUFFERED=1 SINGULARITYENV_PYTHONDONTWRITEBYTECODE=1
module load singularity
srun --cpu-bind=none -n1 singularity exec -B /scratch,/project /project/k10018/sw/images/eq-annot/colabfold.sif python "$W/code/benchmark_full.py" "$SLURM_ARRAY_TASK_ID"
