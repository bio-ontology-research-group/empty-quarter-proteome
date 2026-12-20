set -eo pipefail
raw=../../../analysis/revision/discovery/raw
if test -s cog.ids; then
 gzip -dc "$raw/COGorg24.gene.tab.gz" | LC_ALL=C awk 'NR==FNR{a[$1]=1;next} $6 in a' cog.ids - > loci.tsv
 cut -f4 loci.tsv|sort -u > assemblies
 awk -F, 'NR==FNR{a[$1]=1;next} $1 in a' assemblies "$raw/cog-24.org.csv" > organisms.csv
 wc -l cog.ids loci.tsv assemblies organisms.csv
fi
