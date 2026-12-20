awk -F '\t' '$4=="ok"&&$13==1{print $1;if($10==0)print $6}' ../P259/rows.tsv | LC_ALL=C sort -u >ids_all
