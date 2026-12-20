set -eu
blastp -version
python3 -V
python3 -c 'import Bio;print(Bio.__version__)'
hmmsearch -h|head -3
search(){
 blastp -seg yes -comp_based_stats 2 -query "$1" -subject "$2" -evalue 0.01 -max_target_seqs 611283 -outfmt '6 qseqid sseqid qstart qend sstart send length gaps pident evalue bitscore slen'
}
search pilot.fa pilot.fa > pilot
cat pilot
test "$(wc -l <pilot)" = 2
search tails.fa tails.fa > pair
search q.fa ../P198/independent.fa > hits
