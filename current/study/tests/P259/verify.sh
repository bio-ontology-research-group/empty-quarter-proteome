set -eu
d=../../../analysis/sorting_draft/inputs
awk -F'\t' 'NR==FNR{if($5=="F31Dr2__self_SemiBin_169::F31Dr2_574798_2"&&$3==$6) prior[$4]=$1;next}
$4=="ok"{if(($1 in prior)!=$9||($9&&prior[$1]!=$6))exit 1
n[$3]++;p[$3]+=$9;e[$3]+=$10;hits+=$9;other+=$11;if($11)fam[$7]++
}END{for(i in n){a+=p[i]/n[i];b+=(p[i]+e[i])/n[i]} print length(n),hits,a/length(n),b/length(n),other,length(fam)}' ../P254/rows.tsv rows.tsv
awk -F'\t' 'NR==FNR{c[$1]=$2;next}$4=="ok"{split($1,g,"::");if(c[g[1]]>=90){n[$3]++;h[$3]+=$9;k++;t+=$9}}END{for(i in n)a+=h[i]/n[i];print "CheckM",k,t,length(n),a/length(n)}' "$d/taxonomy_r232.tsv" rows.tsv
awk '$5=="True"{a[$2]++}END{print length(a),"size matched orders"}' gate.log
