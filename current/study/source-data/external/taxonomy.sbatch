#!/bin/bash
#SBATCH --job-name=china-gtdb
#SBATCH --time=36:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=220G
#SBATCH --output=gtdb-%j.log
set -euo pipefail
# run in a folder holding the 1,701 genome sequences in genomes/
module load gtdb-tk/2.7.2
export TMPDIR=$PWD/tmp; mkdir -p $TMPDIR
gtdbtk classify_wf --genome_dir genomes --extension fna --out_dir out --cpus 32 --pplacer_cpus 8 --tmpdir $TMPDIR
