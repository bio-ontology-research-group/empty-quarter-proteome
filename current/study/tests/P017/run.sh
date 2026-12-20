set -eu
sha256sum -c freeze.sha
raw=../../../analysis/revision/discovery/raw
diamond version
python3 -c 'import Bio,sys; print(sys.version,Bio.__version__)'
python3 prepare.py
search_prefixes(){
 diamond blastp -d "$1" -q prefix.fa --ultra-sensitive --masking 0 --comp-based-stats 1 -k 0 --threads 4 --tmpdir . -e .001 --outfmt 6 qseqid sseqid pident qstart qend evalue bitscore -o "$2.tsv" --quiet
}
diamond makedb --in pilot.fa -d pilot --quiet
search_prefixes pilot pilot
cat pilot.tsv
awk '$1==$2 && $5-$4>=59 {a[$1]=1} /^rev/{exit 1} END{if(length(a)!=5)exit 1}' pilot.tsv
test "$(ls "$raw"/mags/*.faa|wc -l)" = 96
cat "$raw"/mags/*.faa | diamond makedb -d negev --threads 4 --quiet
for x in negev "$raw/cog"; do
 name=$(basename "$x")
 diamond dbinfo -d "$x"
 search_prefixes "$x" "$name"
 awk '$5-$4>=59 && $3>=30 {print $1}' "$name.tsv"|sort|uniq -c
done
