#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=eqh_p2_prof
#SBATCH --nodes=1
#SBATCH --time=12:00:00
#SBATCH --output=%x-%j.out
# Archaea: pools the mapped reads of every site-visit (all layers and replicates), then calls variants per gene with inStrain.
set -uo pipefail
W=${W:?set W to the work folder}
source ${EQ_DATA:?set EQ_DATA to the data-environment script (eq_ids, eq_reads)}
export PATH=${MAPPING_ENV:?set MAPPING_ENV to the bin folder of the mapping environment}:$PATH
export TMPDIR=$W/tmp; mkdir -p $TMPDIR $W/bam_st $W/is_st
awk -F'\t' 'NR>1 && $2=="site" {print "S"$4"_"$3"\t"$1}' $EQ_SAMPLES > $W/ref/units_site_trip.tsv
cut -f1 $W/ref/units_site_trip.tsv | sort -u > $W/ref/units.txt
one() {
  U=$1; [ -s $W/is_st/$U.done ] && return 0
  B=$W/bam_st/$U.bam
  if [ ! -s $B.bai ]; then
    L=$(awk -v u=$U -v w=$W '$1==u {printf "%s/bam/%s.bam ", w, $2}' $W/ref/units_site_trip.tsv)
    samtools merge -f -@ 4 $B $L && samtools index $B || return 1
  fi
  rm -rf $W/is_st/$U.IS
  inStrain profile $B $W/ref/ref.fa -o $W/is_st/$U.IS -p 14 -g $W/ref/genes.fna -s $W/ref/ref.stb \
     --min_mapq 2 --skip_mm_profiling --min_genome_coverage 2 --skip_plot_generation > $W/logs/is_st.$U.log 2>&1 \
     && [ -s $W/is_st/$U.IS/output/$U.IS_genome_info.tsv ] && date > $W/is_st/$U.done
}
export -f one; export W
xargs -a $W/ref/units.txt -P 24 -I{} bash -c 'one {}'
echo PROFILE_DONE $(ls $W/is_st/*.done | wc -l) of $(wc -l < $W/ref/units.txt)
