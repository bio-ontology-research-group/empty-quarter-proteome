set -eu
R=../analysis
zcat "$R/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz" | awk -F'\t' '
$1~/::V57PRr2_115942_2$/ {k=$2 FS $3 FS $4; j=k FS $6; f[j]=$11; st[j]=$9;pf[j]=$17;if ($6==$4) {idx[k]=$4; strand[k]=$9}}
END{for(k in idx){s=strand[k]; d=(s=="+"?1:-1);a=k FS (idx[k]-d);b=k FS (idx[k]+d);if(st[a]==s&&st[b]==s&&pf[a]=="CstA,CstA_5TM"&&pf[b]=="ArsA_ATPase"){n++;u[f[a]]++;v[f[b]]++;if(f[b]~/::37PRr2_1365545_24$/ && f[a]~/::(F28PRr2_282506_29|V35PRr2_73335_733)$/) m++}}
print length(idx),n,m;for(i in u)print i,u[i];for(i in v)print i,v[i]}'|sort
zcat "$R/revision/biology/evidence/family_carriers.tsv.gz" | awk -F'\t' '$1~/::(F2Dr1_2432081_2|V35PRr2_73335_733)$/ {print $2}'|tr , '\n'|sort|uniq -d |awk -F'\t' 'NR==FNR{g[$1];next} $1 in g{split($2,a,";");o[a[4]]++;n++}END{print n,length(o)}' - <(zcat "$R/revision/biology/evidence/taxonomy.tsv.gz")
zcat "$R/revision/habitat_tests_by_family.tsv.gz" |awk -F'\t' 'NR==FNR{if($6=="True"){a[$7];a[$8]}next} FNR==1{for(i=1;i<=NF;i++)if($i=="habitat_marker_km")k=i} $1 in a {print $1,$9,$k;delete a[$1]}END{for(f in a)print f,"unlisted"}' tests/P152/windows.tsv - 
