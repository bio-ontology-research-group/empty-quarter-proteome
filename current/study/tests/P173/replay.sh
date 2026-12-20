set -eo pipefail
awk -F, '$6==1 && /T8Dr1__single_SemiBin_53/{print $8}' cases.csv >queries
gzip -dc members.gz | awk 'NR==FNR{q[">"$1];next} /^>/&&NF==1{b=($1 ~ /^>F34PRr2__/);next} /^>/{keep=($1 in q)} b{print >"reference.fa"} keep{print >"query.fa"}' queries -
blastp -version
blastp -query query.fa -subject reference.fa -outfmt '6 qseqid sseqid pident qlen slen qstart qend sstart send gaps length bitscore' -max_hsps 1 >blast.tsv
awk '($11-$10)>=0.8*$4 && ($11-$10)>=0.8*$5 && $3>=70 && !seen[$1]++' blast.tsv
