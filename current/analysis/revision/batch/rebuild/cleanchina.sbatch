#!/bin/bash
#SBATCH -A k10018
#SBATCH -p workq
#SBATCH -N1
#SBATCH -c192
#SBATCH --hint=nomultithread
#SBATCH -t 02:00:00
#SBATCH -J clean-china
#SBATCH -o /scratch/project/k10018/work/proteome-clean-20261223/logs/%x-%j.out
set -euo pipefail
W=/scratch/project/k10018/work/proteome-clean-20261223
export TMPDIR=$W/tmp SINGULARITY_TMPDIR=$W/tmp SINGULARITY_CACHEDIR=$W/tmp/singularity; mkdir -p $TMPDIR
module load singularity
P=(singularity exec -B /scratch,/project /project/k10018/sw/images/eq-annot/colabfold.sif python)
M=(singularity exec -B /scratch,/project /project/k10018/sw/images/eq-annot/mmseqs2.sif mmseqs)
"${P[@]}" $W/cleanchina.py prepare
"${M[@]}" version
"${M[@]}" easy-search $W/china/query.faa $W/china/targets.faa $W/china/hits.tsv $W/tmp/clean-china --threads 192 --min-seq-id 0.3 -c 0.5 --cov-mode 0 -s 7.5 -e 0.001 --max-seqs 5 --format-output query,target,pident,qcov,tcov,bits
"${P[@]}" $W/cleanchina.py collect
rm -rf $W/tmp/clean-china $W/china/query.faa
echo CLEANCHINA_END
