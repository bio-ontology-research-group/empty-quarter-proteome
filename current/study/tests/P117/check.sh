set -eu -o pipefail
d=../../../analysis/sorting_draft
f=$d/results/shortlist/shortlist_loci_genes.tsv.gz
t=$d/inputs/taxonomy_r232.tsv
sha256sum "$f" "$t"
awk -W version 2>&1 |head -2
gzip -dc "$f"|awk -f check.awk "$t" - |sort > windows.tsv
python3 - <<'PY'
import csv
rows=list(csv.reader(open('windows.tsv'),delimiter='\t'))
for c in [0,4,5,6,7,8,(4,5)]:
 r=[x for x in rows if not c or (int(x[4])*int(x[5]) if c==(4,5) else int(x[c]))]
 print(c,len(r),len(set(x[0] for x in r)),len(set(x[3] for x in r)))
 if c==8:
  for x in r:print(x)
assert all(x[3] not in ('','o__') for x in rows)
assert not any(int(x[4])*int(x[5]) for x in rows)
print('Wilson upper limit zero of 36',3.84146/(36+3.84146))
PY
