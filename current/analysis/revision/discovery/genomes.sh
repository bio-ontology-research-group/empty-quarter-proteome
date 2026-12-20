set -eu
tail -n+2 raw/assembly.tsv |cut -f1,2|xargs -n2 -P6 bash -c '
id=$1.1_$2
url=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/${1:4:3}/${1:7:3}/${1:10:3}/$id/${id}_genomic.fna.gz
f=raw/mags/$1
[ -s $f.faa ] && exit 0
curl -fsSL --retry 2 "$url" -o $f.gz && gzip -t $f.gz && zcat $f.gz |sed "s/^>/>$1:/" >$f.fa && prodigal -q -p single -i $f.fa -a $f.faa -f gff -o $f.gff || echo "$url"
' _
