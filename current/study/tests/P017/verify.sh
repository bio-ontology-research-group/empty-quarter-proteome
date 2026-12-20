set -eu
raw=../../../analysis/revision/discovery/raw
python3 check.py
python3 prepare.py
diamond dbinfo -d negev
diamond dbinfo -d "$raw/cog"
LC_ALL=C grep -h '^>' "$raw"/mags/*.faa |wc -l
sha256sum "$raw"/mags/*.faa "$raw"/cog.dmnd ../../literature/P016/model.cif ../../literature/P016/ortiz/{ref.gb,refseq.gb,locus.faa} > inputs.sha
for f in negev cog; do
 awk '$1=="D" && $3>=30 && $4+59<=$5 && $6<=.001{print $2}' "$f.tsv" |LC_ALL=C sort -u > "$f.check"
 cmp "$f.check" "$f.ids"
 wc -l "$f.check"
done
