set -eu
zcat ../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz | awk -F'\t' -v id="$(cat ids)" 'NR==1{for(i=1;i<=NF;i++) a[$i]=i} $a["focal_family"]==id&&$a["offset"]=="0"{print $a["gene"],$a["product"]}' >products
zcat members.gz | awk 'NR==FNR{p[$1]=$2;next} /^>/{g=substr($1,2);ok=/partial=00/;next}ok{n++;s[$0]++;t=substr($0,length-49);if(t~/C/) c++;if(p[g]=="MYXO-CTERM"){m++;if(t~/C/)y++;if(t~/GC/)gc++}} END{print n,length(s),c,m,y,gc;exit !(n==362&&length(s)==355&&c==18&&m==184&&y==13&&gc==1)}' products -
hmmpress -f models >press.log
hmmscan --cut_ga --tblout scan.tbl models panel.fa >scan.log
test "$(grep -vc '^#' scan.tbl)" = 0
awk '$4>=70&&$11<=1e-5{a[$2]++}END{print length(a)}' hits
blastp -version
hmmsearch -h|head -2
