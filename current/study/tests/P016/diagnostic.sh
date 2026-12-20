set -eu
sha256sum -c freeze.sha
python3 -V
blastp -version
python3 prepare.py
search_panel() {
blastp -query "$1" -subject "$2" -seg no -max_target_seqs 1000 -max_hsps 1 -outfmt '6 qseqid sseqid pident qstart qend qlen sstart send slen evalue bitscore'
}
search_panel test.fa test.fa > unmasked-pilot.tsv
awk '$10<=1e-5 && length($1)==1 {print; if($1!=$2) exit 1;n++}END{if(n!=5)exit 1}' unmasked-pilot.tsv
search_panel anchors.fa panel.fa > unmasked.tsv
