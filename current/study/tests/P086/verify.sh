set -eu
f=../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz
sha256sum -c tests/P086/freeze
zcat "$f" | awk -F '\t' '$1~/34084_13$/ {n++; if(!$5){a[$2]++;l++}else if($16!="-")b++;if($16~/K(1019[678]|1731[567]|1053[78]|2504[567]|247(09|10|11)|1054[349]|2506[789]|1055[023]|105(59|60|61)|104(39|40))/)p++}END{print n,length(a),l,b,p+0;exit (length(a)!=549||l!=559||p>0)}'
