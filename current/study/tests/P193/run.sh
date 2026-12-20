set -eo pipefail
sha256sum -c freeze
sha256sum -c slurm-17027089.out
zcat pf.gz >pf.hmm
python3 pilot.py
hmmsearch --cut_ga --tblout pilot.tbl pf.hmm pilot.fa >pilot.out
test "$(awk '!/^#/{print $1}' pilot.tbl|sort|xargs)" = "yjjxfull yjjxmask"
for mode in full masked; do
 zcat members.gz >input.fa
 if [ "$mode" = masked ]; then sed -i '/^>/!s/^.\{20\}/XXXXXXXXXXXXXXXXXXXX/' input.fa; fi
 hmmsearch --cpu 2 --cut_ga --noali --tblout $mode.tbl pf.hmm input.fa >$mode.out
done
python3 count.py
