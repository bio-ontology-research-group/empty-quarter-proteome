#!/bin/bash
#SBATCH -A k10018
#SBATCH -p workq
#SBATCH -N1
#SBATCH -n1
#SBATCH -c192
#SBATCH --hint=nomultithread
#SBATCH -t 02:00:00
#SBATCH -J prot-secondary-transfer
#SBATCH -o /scratch/project/k10018/work/extensions-20261205/proteome/logs/secondary-%j.log
set -euo pipefail
W=/scratch/project/k10018/work/extensions-20261205/proteome
O=$W/results/external_secondary
export TMPDIR=$W/tmp SINGULARITY_TMPDIR=$W/tmp SINGULARITY_CACHEDIR=$W/tmp/singularity
export SINGULARITYENV_OPENBLAS_NUM_THREADS=1 SINGULARITYENV_OMP_NUM_THREADS=1
module load singularity
P=(singularity exec -B /scratch,/project /project/k10018/sw/images/eq-annot/colabfold.sif python)
M=(singularity exec -B /scratch,/project /project/k10018/sw/images/eq-annot/mmseqs2.sif mmseqs)
"${P[@]}" "$W/code/qaidam_handoff.py"
"${P[@]}" "$W/code/external_secondary_prepare.py" targets
"${P[@]}" "$W/code/external_secondary_prepare.py" pilot
start=$(date +%s)
"${M[@]}" easy-search "$O/query_pilot.faa" "$O/targets.faa" "$O/pilot_hits.tsv" "$W/tmp/external-pilot" --threads 192 --min-seq-id 0.3 -c 0.5 --cov-mode 0 -s 7.5 -e 0.001 --max-seqs 5 --format-output query,target,pident,qcov,tcov,bits
end=$(date +%s)
seconds=$((end-start))
echo "$seconds" > "$O/pilot_seconds.txt"
# At most 5,400 seconds for ~3,474 genomes: conservative linear pilot scaling.
if [ "$((seconds*3474/16))" -gt 5400 ]; then
 echo "Timed search pilot exceeds remaining two-hour allocation; full secondary search stopped." > "$O/README.md"; exit 0
fi
"${M[@]}" easy-search "$O/query_targets.faa" "$O/targets.faa" "$O/hits.tsv" "$W/tmp/external-full" --threads 192 --min-seq-id 0.3 -c 0.5 --cov-mode 0 -s 7.5 -e 0.001 --max-seqs 5 --format-output query,target,pident,qcov,tcov,bits
"${P[@]}" "$W/code/external_secondary_summary.py"
rm -rf "$W/tmp/external-pilot" "$W/tmp/external-full"
gzip "$O/hits.tsv"
rm -f "$O/query_targets.faa" "$O/query_pilot.faa"
