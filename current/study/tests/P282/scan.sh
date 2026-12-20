set -eu
hmmsearch --max --cut_ga --domtblout all.tbl ../P275/domain.hmm all.fa >all.log
hmmscan --max --cut_ga --domtblout scan.tbl ../P031/models all.fa >scan.log
awk '$1!~/^#/ && $17-$16>=60{print $1,$4,$16,$17,$18,$19,$14}' all.tbl |sort >forward
awk '$1=="DUF1529" && $17-$16>=60{print $4,$1,$16,$17,$18,$19,$14}' scan.tbl |sort >reverse
diff forward reverse
cat forward
! grep '^rev' forward
