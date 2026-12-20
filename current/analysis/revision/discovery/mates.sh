set -eu
mkdir -p raw/mate
for f in raw/rna/*.fa.gz;do ln -sf "../rna/${f##*/}" raw/mate/;done
sed 's@raw/rna@raw/mate@g;s/NR%4==1||NR%4==2/NR%4==3||NR%4==0/' map.sh |bash
sed 's@raw/rna@raw/mate@g' count.py|python3
sed 's@raw/rna@raw/mate@g;s@results/@results/mate_@g' expression.py|python3
