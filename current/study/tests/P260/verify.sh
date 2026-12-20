set -eu
hmmpress -f models >/dev/null
hmmscan --cpu 1 --cut_ga --tblout scan models panel.fa >/dev/null
awk 'NR==FNR{if($1!~/^#/) a[$3,$1]=1;next}FNR>1{p=(($1,"VKOR") in a && ($6,"SPW") in a && $2==$8 && $19);if(p!=$20)exit 1;n[$3]++;y[$3]+=p;if(p){b[$7]++;m++}}END{for(k in n)t+=y[k]/n[k];print m,length(b),length(n),t/length(n);exit !(m==26 && length(b)==13 && length(n)==21)}' scan calls.tsv
zcat ../../../analysis/sorting_draft/inputs/og_annot.tsv.gz | awk -F '\t' 'NR==FNR{if(FNR>1&&$10==0)f[$7]=$11;next}($1 in f){print $1,$6,f[$1];if($1 in f){if(($6~/((^|,)SPW(,|$))/ && 1)!=f[$1])bad=1;delete f[$1]}}END{print length(f),"missing"; for(k in f) print k,f[k];exit (bad||length(f)!=9)}' calls.tsv - >annotations
cat annotations
awk 'NR==FNR{if($2=="-")blank[$1]=1; if(NF==2&&$2==0)missing[$1]=1;next}FNR>1&&$20&&!$11{m+=($7 in missing);b+=($7 in blank)}END{print m,b;exit !(m==7&&b==3)}' annotations calls.tsv
