from collections import Counter,defaultdict
import gzip
from pathlib import Path
src=Path(__file__).resolve().parents[4]/'analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz'
m='V30PRr1__self_SemiBin_1464::V30PRr1_1521815_49'
f='F27Dr1__single_SemiBin_111::F27Dr1_263647_7'
target=Counter(['CCG','FAD-oxidase_C','FAD_binding_4','Fer4_8'])
def hit(row):return Counter(row[16].split(','))==target
windows=defaultdict(dict)
with gzip.open(src,'rt') as fin:
 next(fin)
 for line in fin:
  r=line.rstrip('\n').split('\t')
  if r[0] not in (m,f):continue
  key=tuple(r[:4])
  i=int(r[4])
  assert i not in windows[key]
  windows[key][i]=r
pairs={}
for fam,other in [(m,f),(f,m)]:
 W=[w for k,w in windows.items() if k[0]==fam]
 assert all(w[0][10]==fam for w in W)
 print(fam,len(W),len({w[0][1] for w in W}),Counter(w[0][16] for w in W).most_common(10))
 edges=[(w[0],w[i]) for w in W for i in [-1,1] if i in w]
 print('flanks',len(edges),'no pfam',sum(r[16]=='-' for _,r in edges),'breaks',2*len(W)-len(edges))
 print('break or absent annotation',sum(any(i not in w or w[i][16]=='-' for i in [-1,1]) for w in W))
 matches=[(a,b) for a,b in edges if hit(b)]
 print('hits',len(matches),len(set(a[9] for a,b in matches)),len(set(a[1] for a,b in matches)),Counter(b[10] for a,b in matches))
 print('reciprocal',Counter(b[16] for a,b in edges if b[10]==other))
 pairs[fam]={frozenset([a[9],b[9]]) for a,b in edges if b[10]==other}
print('shared edges',len(pairs[m]&pairs[f]),'unshared',len(pairs[m]^pairs[f]))
alt=[(w[0],w[i]) for k,w in windows.items() if k[0]==m for i in [-1,1] if i in w and w[i][10]!=f and hit(w[i])]
fg={k[1] for k in windows if k[0]==f}
with gzip.open(src.parents[2]/'inputs/og_annot.tsv.gz','rt') as fin:
 names={b[10] for a,b in alt}
 pf={r[0]:r[5] for r in (line.rstrip('\n').split('\t') for line in fin) if r[0] in names}
for a,b in alt:print(a[1],a[16],b[10],pf.get(b[10]),'co-carrier',a[1] in fg)
