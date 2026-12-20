set -euo pipefail
export TMPDIR=$PWD
python3 -V
diamond version
python3 prepare.py
function match_segments {
diamond blastp --sensitive --masking 1 --id 30 --query-cover 70 -k 0 -e 1e-5 -p 6 -d "$1" -q "$2.fa" -o "$2.tsv" --outfmt 6 qseqid sseqid pident qcovhsp qlen slen sstart send evalue bitscore --tmpdir . --quiet
}
diamond makedb --in toy.fa -d toy --quiet
match_segments toy probe
cat probe.tsv
test "$(cut -f1,2 probe.tsv|sort|xargs)" = 'x both x self y both y partner'
match_segments ../../../analysis/revision/discovery/raw/cog query
