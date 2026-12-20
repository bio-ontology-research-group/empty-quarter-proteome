set -eo pipefail
export LC_ALL=C
zcat ../../../analysis/sorting_draft/inputs/og_by_species.tsv.gz | awk -F'\t' '$1~/::F38Dr3_87927_42$/{print $3}'|tr , '\n'|sort -u|comm -23 - <(sort ../P041/ids)|diff - ids
zcat bins.gz|awk -F'\t' '{a[$1]; if($8~/::F38Dr3_87927_42$/ && $14~/(^|,)ko:K00836(,|$)/) b[$1]; if($14~/(^|,)ko:K06720(,|$)/ || tolower($11)~/ectoine synthase/ || $15~/(^|,)Ectoine_synth(,|$)/)c[$1]; if($14~/(^|,)ko:K13745(,|$)/)d[$1]}END{print length(a),length(b),length(c),length(d);for(i in a) print i, (i in b),(i in c),(i in d) >"raw"}'
sort raw|diff - <(awk -F'\t' 'NR>1{print $1,($3>0),($8>0),($7>0)}' bins.tsv|sort)
