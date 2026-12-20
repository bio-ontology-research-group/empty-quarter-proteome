set -eu
sha256sum -c freeze
sha256sum -c slurm-17031288.out
hmmpress -f model
hmmscan --max --cut_ga --domtblout scan.tbl model all.fa >scan.log
awk '!/^#/{print $4,$16,$17}' scan.tbl|sort >observed
awk '!/^#/{print $1,$16,$17}' all.tbl|sort >expected
diff expected observed
awk -F '\t' 'NR>1{m=($5~/^54PRr2/);print NR-2,m,$8,$10,$11,$12; n[m]++;h[m]+=$12; lab+=($8=="DUF378"&&$12); if(!m&&$10>=70&&$10<=75) same++;if($12)o[$2]++} END{print n[1],h[1],n[0],h[0],lab,same,length(o);exit !(n[1]==11&&h[1]==10&&n[0]==5&&!h[0]&&lab==7&&same==2&&length(o)==4)}' results.tsv
test "$(wc -l <observed)" = 10
test "$(grep -c '^>' all.fa)" = 1632
