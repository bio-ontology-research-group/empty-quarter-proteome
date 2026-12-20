set -eo pipefail
export LC_ALL=C
raw=../../../analysis/revision/discovery/raw
zcat "$raw"/COGorg24.faa.gz|grep -A6 -Ff accessions >raw.fasta
zcat "$raw"/COGorg24.gene.tab.gz|grep -Ff accessions >genes
