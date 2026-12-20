awk -F'\t' '$5=="F31Dr2__self_SemiBin_169::F31Dr2_574798_2" && $8=="test" && $3==$6{print $2}' tests/P254/rows.tsv|sort|uniq -c
