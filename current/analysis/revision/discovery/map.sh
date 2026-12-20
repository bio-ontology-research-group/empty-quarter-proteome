set -eu
[ "$(ls raw/mags/*faa|wc -l)" = 96 ]
[ -s raw/ref.mmi ] || (cat raw/mags/*.fa >raw/all.fa; minimap2 -x sr -d raw/ref.mmi raw/all.fa)
find raw/rna -name '*.fa.gz' | xargs -r -n1 -P3 bash -c '
set -eo pipefail
f=${1%.fa.gz}
[ -s $f.bam ] && exit 0
zcat "$1"| awk "NR%4==1||NR%4==2" |minimap2 -t3 -ax sr raw/ref.mmi - 2>$f.map |samtools view -b -F 2308 -q 30 -o $f.incomplete
mv $f.incomplete $f.bam' _
