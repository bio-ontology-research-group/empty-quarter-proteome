set -euo pipefail
export TMPDIR="$PWD"
diamond version
python3 -c 'import Bio,sys; print(Bio.__version__,sys.version)'
python3 prepare.py
function match_proteins {
 diamond makedb --in "$1.fa" -d "$1" -p 4 --quiet
 diamond blastp -d "$1" -q "$2.fa" --sensitive --id 50 --query-cover 80 --subject-cover 80 -k 0 -e 1e-5 -p 4 -o "$1.tsv" --outfmt 6 qseqid sseqid pident qcovhsp scovhsp evalue bitscore
}
match_proteins toy one
test "$(cut -f2 toy.tsv)" = self
match_proteins ng eq
python3 tally.py
