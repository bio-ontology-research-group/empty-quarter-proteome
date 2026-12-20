set -eo pipefail
awk '10*$3>=7*$4 && 5*($4-$5)>=4*$6 && 5*($4-$5)>=4*$7 {print $1}' search.tsv|sort -u >matched
awk 'NR==FNR{a[">"$1]=1;next} /^>/{keep=$1 in a} keep' matched search.fa >confirm.fa
blastp -query confirm.fa -subject ref.fa -max_target_seqs 10000 -evalue 1e-5 -outfmt '6 qseqid qlen slen qseq sseq' |awk '{n=length($4);i=p=0;for(j=1;j<=n;j++){a=substr($4,j,1);b=substr($5,j,1);i+=a==b;p+=(a!="-"&&b!="-")} if(i/n>=.7&&p/$2>=.8&&p/$3>=.8)print $1}' | sort -u >confirmed
diff matched confirmed
wc -l confirmed
cut -d: -f1 confirmed|sort -u|wc -l
