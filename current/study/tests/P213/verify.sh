set -eo pipefail
export LC_ALL=C
sha256sum -c hash
d=../../../analysis/sorting_draft
zcat "$d/results/shortlist/shortlist_loci_genes.tsv.gz"|awk -F'\t' '$1~/::V30PRr1_1521815_49$/ && ($6-$4==1||$6-$4==-1){n++;a+=($17!="-"); f=($11~/::F27Dr1_263647_7$/); b[f,$17]++;if(f||$17=="CCG,FAD-oxidase_C,FAD_binding_4,Fer4_8")print f,$17,$2,$10 >"edges"}END{print n,a;for(i in b)if(i~/^1/)print i,b[i]}'
awk '$1==0{print $3}' edges|sort -u|comm -23 - <(zcat "$d/inputs/og_by_species.tsv.gz"|awk -F'\t' '$1~/::F27Dr1_263647_7$/{print $3}' |tr ',' '\n'|sort)
zcat bins.gz|awk -F'\t' '$15=="CCG,FAD-oxidase_C,FAD_binding_4,Fer4_8"{print $1}'|sort -u >any
python3 - <<'PY'
import hashlib
O={r[0]:r[3].split(';')[3].removeprefix('o__') for r in (l.split('\t') for l in open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')) if r[0]!='genome'}
for f in ['ids','any','matched']:
 s=[O[l.split()[0]] for l in open(f)]
 print(f,len(s),sum(int(hashlib.sha256(o.encode()).hexdigest(),16)%2==0 for o in s))
PY
