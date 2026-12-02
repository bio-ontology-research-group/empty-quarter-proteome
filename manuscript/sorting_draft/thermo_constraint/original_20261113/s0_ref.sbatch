#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=shared
#SBATCH --job-name=eqh_p2_ref
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=%x-%j.out
set -euo pipefail
W=${W:?set W to the work folder}
source ${EQ_DATA:?set EQ_DATA to the data-environment script (eq_ids, eq_reads)}
export PATH=${MAPPING_ENV:?set MAPPING_ENV to the bin folder of the mapping environment}:$PATH
mkdir -p $W/ref $W/bam
python $W/code/s0_ref.py $W $EQ_MAGS ${EXT:?set EXT to the external-validation root}
bowtie2-build --threads 8 $W/ref/ref.fa $W/ref/ref > $W/logs/bt2build.log 2>&1
samtools faidx $W/ref/ref.fa
eq_ids site > $W/ref/samples.txt
wc -l $W/ref/samples.txt
echo P2_REF_DONE
