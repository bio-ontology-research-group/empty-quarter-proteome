set -eu
awk 'FILENAME~/dom$/ && !/^#/ {a[$1]=$18;next}
FILENAME~/gramp$/ && $3=="Signal" {p[$1]=$6;next}
FILENAME==ARGV[3] && $3=="Signal" {n[$1]=$6;next}
FILENAME~/calls.tsv$/ && $5==1 {j=(p[$1]>0 && n[$1]>0 && p[$1]<a[$1] && n[$1]<a[$1]); t+=j;r+=j*$6;k+=$6;c++; e+=j && p[$1]==n[$1]}
END{print t,c,r,k,e;exit !(t==139&&c==169&&r==15&&k==20&&e==25)}' ../P043/allga.dom target.gramp "${1:-target.gramn}" ../P043/calls.tsv
