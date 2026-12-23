#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=proteome-clean
#SBATCH --nodes=1
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/project/k10018/work/proteome-clean-20261223/logs/%x-%j.out
[ -n "$EQ_ENVS_MOUNTED" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
set -euo pipefail
W=/scratch/project/k10018/work/proteome-clean-20261223
export PATH=$W/venv/bin:$PATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=3 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$W/tmp
mkdir -p $TMPDIR; cd $W/clean/analysis
# one build: same-batch comparisons, flagged genomes excluded, full precision, all three tests
[ -d revision/batch/results-batch-only ] || cp -r revision/batch/results revision/batch/results-batch-only
[ -f sorting_draft/inputs/excluded_genomes.original.txt ] || cp sorting_draft/inputs/excluded_genomes.txt sorting_draft/inputs/excluded_genomes.original.txt
cat sorting_draft/inputs/excluded_genomes.original.txt revision/flags/mag_exclusion_union.txt | sort -u > sorting_draft/inputs/excluded_genomes.txt
wc -l sorting_draft/inputs/excluded_genomes.txt
g++ -include functional -O3 -std=c++17 -fopenmp -fPIC -shared -ffp-contract=off revision/null/sparse_rlm.cpp -o revision/null/sparse_rlm.so
python3 revision/batch/refit.py; echo REFIT_DONE
OMP_NUM_THREADS=1 python3 revision/batch/robust.py; echo ROBUST_DONE
python3 revision/batch/full_robust.py; echo FULL_DONE
OMP_NUM_THREADS=1 python3 revision/batch/compare.py; echo COMPARE_DONE
