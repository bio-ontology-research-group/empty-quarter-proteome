set -eu
src=../../../analysis
awk 'FILENAME==ARGV[1]{bad[$1]=1;next}
FILENAME==ARGV[2]{if($2>=90&&$3<=5&&!($1 in bad)){split($4,t,";");if(length(t[4])>3)order[$1]=t[4]}next}
FILENAME==ARGV[3]{m[$1]=1;next}
{split($1,f,"::");g=f[1];sub(/_[0-9]+$/,"",f[2]);if($3=="old")a[g]=f[2];if($3=="new"&&$6<=0.05/151)b[g]=f[2]}
END{for(g in a)if(g in b && g in m){n++;if(g in order && a[g]!=b[g]){print g,order[g];k++;o[order[g]]=1;split(g,p,"__");s[p[1]]=1}}print n,k,length(o),length(s);if(n!=20||k!=12||length(o)!=7||length(s)!=10)exit 1}' "$src/revision/flags/mag_exclusion_union.txt" "$src/sorting_draft/inputs/taxonomy_r232.tsv" ../P045/ids "${1:-../P250/masked.tsv}"
