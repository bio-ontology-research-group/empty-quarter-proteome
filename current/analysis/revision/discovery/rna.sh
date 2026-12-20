set -eu
export HOME=$PWD/raw/config
mkdir -p $HOME/.ncbi raw/rna
[ -s "$HOME/.ncbi/user-settings.mkfg" ] || vdb-config -s /LIBS/GUID=$(cat /proc/sys/kernel/random/uuid)
python3 - <<'PY' > results/ranges.tsv
import csv,random
r=random.Random(9517)
for x in csv.DictReader(open('raw/PRJEB52014.tsv'),delimiter='\t'):
 i=r.randint(1,int(x['read_count'])//2-500000)
 print(x['run_accession'],i,i+499999,sep='\t')
PY
xargs -P6 -n3 bash -c '
set -eo pipefail
f=raw/rna/$1
[ -s $f.fa.gz ] && exit 0
raw/sratoolkit*/bin/fastq-dump --fasta 0 -N "$2" -X "$3" --split-spot -Z https://sra-pub-run-odp.s3.amazonaws.com/sra/$1/$1 2>$f.log |gzip -1 >$f.part
[ "$(zcat $f.part|wc -l)" = 2000000 ] && mv $f.part $f.fa.gz
' _ <results/ranges.tsv
