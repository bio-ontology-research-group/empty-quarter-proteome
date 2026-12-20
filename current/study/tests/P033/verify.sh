set -eu
hmmpress -f models
hmmscan --cut_ga --domtblout scan.tsv models all.fa >scan.log
awk '!/^#/{print $4,$2,$18,$19}' scan.tsv|sort >scanned
awk '!/^#/{print $1,$5,$18,$19}' all.tbl|sort >searched
cmp scanned searched
zcat ../P008/members.gz |awk '/^>/{p=($1==">V38PRr3__self_SemiBin_196::V38PRr3_686963_1")}p' >target.fa
grep -A1 '^>V38PRr3_.*686963_1$' all.fa|tail -1|cmp - <(tail -1 target.fa)
grep 686963 scanned
awk '{c[$2]++;g[$1]++} END{for(i in c)print i,c[i];print length(g)}' scanned
awk '!/^#/{if($4~/^rev/||$2~/PF00582/)exit 1; if(($17-$16+1)/$3>=0.5)c[$2]++} END{for(i in c)print i,c[i]}' scan.tsv
r=../../../analysis/revision/inputs
zcat "$r/eastern_master_genes.tsv.gz"|awk -F'\t' '$8~/::58Sr1_736255_2$/{n++;if($12=="COG0589"){print;m++;if($7!~/::V38PRr3_686963_1$/)exit 1}} END{print n,m;if(n!=390||m!=1)exit 1}'
zcat "$r/family_annotation_long.tsv.gz"|awk -F'\t' '$1~/::58Sr1_736255_2$/{print;n+=$5;if($2=="exact"||$2=="same_stop"){m+=$5;if($3!="S"||$4!="-")exit 1}} END{if(m!=383||n!=390)exit 1}'
python3 -c 'import sys,Bio;print(sys.version,Bio.__version__)'
