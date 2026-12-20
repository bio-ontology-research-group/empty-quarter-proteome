import gzip,collections as c
from pathlib import Path
src=Path('../../../../analysis/sorting_draft')
O='F27Dr1__single_SemiBin_111::F27Dr1_263647_7'
R='F33PRr1__single_SemiBin_10::F33PRr1_1456961_16'
T={l.split()[0]:l.split(';')[3][3:] for l in list(open(src/'inputs/taxonomy_r232.tsv'))[1:]}
genes={}
centres={O:set(),R:set()}
with gzip.open(src/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 for l in f:
  if not l.startswith((O,R)):continue
  x=l.rstrip('\n').split('\t')
  k=x[1],x[2],int(x[5])
  v=x[8],x[9],x[10],x[16]
  assert genes.setdefault(k,v)==v
  if x[4]=='0':
   assert x[0]==v[2]
   centres[x[0]].add(k)
pairs={}
for family in (O,R):
 loci=centres[family]
 S={g for g,_,_ in loci}
 print(family,len(loci),len(S))
 for d in (-1,1):
  P=set()
  seen=0
  for g,t,j in loci:
   strand,name,_,_=genes[g,t,j]
   k=g,t,j+d*(1 if strand=='+' else -1)
   if k not in genes:continue
   seen+=1
   st,id_,fam,_=genes[k]
   if st==strand and fam in centres and fam!=family:
    assert k in centres[fam]
    P.add((name,id_) if family==O else (id_,name))
  pairs[family,d]=P
  print(d,seen,len(P),len({i.split('::')[0] for i,_ in P}))
for d in (-1,1):assert pairs[O,d]==pairs[R,-d]
assert pairs[O,-1]=={tuple(l.split()) for l in open('../pairs')}
N=c.Counter(g for g,_,_ in centres[O])
orders=sorted({T[g] for g in N if T[g]})
counts=c.defaultdict(c.Counter)
for g,t,j in centres[O]:
 if N[g]!=1 or not T[g]:continue
 w=[genes.get((g,t,i)) for i in range(j-2,j+3)]
 if None in w:continue
 if w[2][0]=='-':w.reverse()
 if w[1][0]!=w[2][0]:continue
 if w[1][2]==R:counts[T[g]]['paired']+=1
 elif all(y[2]!=R and 'MR_MLE' not in y[3] for y in w):counts[T[g]]['possible']+=1
print(len(orders),sum(counts.values(),c.Counter()))
for h in range(2):print(h,[o for o in orders[h::2] if counts[o]['paired']>=3 and counts[o]['possible']>=3])
