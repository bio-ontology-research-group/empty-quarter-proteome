set -eu -o pipefail
D=../../../../analysis/sorting_draft/inputs
for x in P108 P041; do
 gzip -dc ../../$x/bins.gz | cut -f1,8 | LC_ALL=C awk -F '\t' '
 NR==FNR {excluded[$1]=1;next}
 FILENAME==ARGV[2] {split($4,a,";"); ord[$1]=substr(a[4],4); ok[$1]=$2+0>=90 && $3+0<=5 && !($1 in excluded); next}
 {seen[$1]=1}
 $2=="F38Dr3__single_SemiBin_96::F38Dr3_87927_42" {b[$1]++}
 $2=="V54PRr1__self_SemiBin_137_sub::V54PRr1_714673_2" {c[$1]++}
 END{for(i in seen){if(!(i in ok))exit 1;print i,b[i]+0,c[i]+0,ok[i],ord[i]}}' "$D/excluded_genomes.txt" "$D/taxonomy_r232.tsv" - | LC_ALL=C sort > $x.raw
 echo "$x"
 awk '$2>0{B++}$3>0{C++}$2>=2{R++;if($4 && $5!=""){o[$5]++;N++}} END {print NR,B,C,R,N;for(i in o)print i,o[i]}' $x.raw
done
test -z "$(join P108.raw P041.raw)"
