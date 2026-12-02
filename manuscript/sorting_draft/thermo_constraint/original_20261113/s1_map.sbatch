#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=eqh_p2_map
#SBATCH --nodes=1
#SBATCH --time=06:00:00
#SBATCH --array=0-68%12
#SBATCH --output=%x-%j.out
# Maps 8 samples per node (24 threads each) to the 237 archaeal genomes; keeps mapped pairs only.
set -uo pipefail
W=${W:?set W to the work folder}
source ${EQ_DATA:?set EQ_DATA to the data-environment script (eq_ids, eq_reads)}
export PATH=${MAPPING_ENV:?set MAPPING_ENV to the bin folder of the mapping environment}:$PATH
mapfile -t ALL < $W/ref/samples.txt
one() {
  S=$1; [ -s $W/bam/$S.done ] && return 0
  read -r R1 R2 SE < <(eq_reads $S)
  T=$W/bam/$S.tmp.$SLURM_JOB_ID
  bowtie2 -p 22 --no-unal --no-mixed --no-discordant -x $W/ref/ref -1 $R1 -2 $R2 2> $W/bam/$S.bt2.log \
    | samtools sort -@ 2 -m 1G -T $T -o $W/bam/$S.bam - && samtools index $W/bam/$S.bam && samtools idxstats $W/bam/$S.bam | awk '{s+=$3} END {print s}' > $W/bam/$S.done
}
for k in $(seq 0 7); do
  i=$((SLURM_ARRAY_TASK_ID * 8 + k)); [ $i -lt ${#ALL[@]} ] && one ${ALL[$i]} &
done
wait
echo MAP_TASK_DONE $SLURM_ARRAY_TASK_ID
