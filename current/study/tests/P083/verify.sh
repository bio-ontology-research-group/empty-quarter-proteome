set -eu
hmmpress -f models
hmmscan --max --cut_ga --domtblout scan.tbl models allseq.fa >scan.log
awk '!/^#/{print $1,$4,$16,$17,$18,$19}' allseq.tbl|sort >expected
awk '!/^#/{print $4,$1,$16,$17,$18,$19}' scan.tbl|sort >observed
cmp expected observed
awk -F '\t' 'NR==FNR{split($1,v," ");h[v[1]]=v[2];w[v[1]]=v[4]-v[3]+1;next}FNR>1{if($33!="True"||$35!="True"){print "excluded",$23,$33,$35;next}if(h[$10]!="ChrB_C"||w[$10]+0<66||h[$23]=="ChrB_C")exit 1; if(w[$23]+0<80){print $23,$24,w[$23]+0;bad[$2]=1;miss++}else ok++;g[$2]=1}END{print ok,miss,length(g),length(bad);if(ok!=134||miss!=14||length(bad)!=14)exit 1}' observed results.tsv
