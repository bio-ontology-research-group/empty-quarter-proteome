set -eu
hmmsearch --cut_ga --domtblout pilot.dom ../P043/fas.hmm ../P043/pilot.fa > /dev/null
awk '!/^#/{a[$1]++} END{print a["5NV6"],a["1W7D"];exit !(a["5NV6"]==4&&a["1W7D"]==1&&length(a)==2)}' pilot.dom
