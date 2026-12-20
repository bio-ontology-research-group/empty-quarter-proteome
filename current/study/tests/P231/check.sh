set -eu
sha256sum -c tests/P231/freeze
(cd tests/P046 && python3 ../P131/check.py | diff ../P131/check.log -)
awk -F '\t' 'NR==FNR {aa[$1]=$11;next}
{n[$1]++; a=aa[$2]; if(a=="C") c[$1]++; if(a==""||a=="-")m[$1]++; if(a!="V"&&a!="I")d[$1]++}
END {for(b in n)if(n[b]>1){total++; C+=(c[b]>0); U+=(m[b]>0); V+=(d[b]==0)}
print total,C,U,V; if(total!=202||C!=0||U!=78||V!=105)exit 1}' tests/P131/results.tsv FS=' ' tests/P046/ids
