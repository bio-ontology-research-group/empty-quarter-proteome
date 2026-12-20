set -eu
hmmsearch -h|head -3
blastp -version
python3 -V
hmmsearch --max --cpu 1 --cut_ga --domtblout pilot.dom ../P043/fas.hmm ../P043/pilot.fa >/dev/null
awk '!/^#/ && $19-$18>=79 {print $1,$18,$19; n[$1]++} END{exit !(length(n)==2 && n["5NV6"]==4 && n["1W7D"]==1)}' pilot.dom
