#!/bin/bash
#SBATCH --job-name=china-tree
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=120G
#SBATCH --output=tree-%j.log
set -euo pipefail
# run in a folder holding the 1,701 genome sequences in genomes/
module load gtdb-tk/2.7.2
export TMPDIR=$PWD/tmp; mkdir -p $TMPDIR
gtdbtk identify --genome_dir genomes --extension fna --out_dir out --cpus 32 --tmpdir $TMPDIR
gtdbtk align --identify_dir out --out_dir out --cpus 32 --skip_gtdb_refs --tmpdir $TMPDIR
for d in bac120 ar53; do
  m=$(ls out/align/gtdbtk.$d.user_msa.fasta* 2>/dev/null | head -1)
  [ -n "$m" ] && gtdbtk infer --msa_file $m --out_dir out --prefix china_$d --cpus 32 --tmpdir $TMPDIR
done
find out -name '*.tree' -o -name '*user_msa*' | xargs ls -la
echo TREES_DONE
