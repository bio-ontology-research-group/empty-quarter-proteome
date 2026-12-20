import gzip,csv,sys
from collections import Counter,defaultdict
from pathlib import Path
base=Path('../analysis')
p=base/'sorting_draft/inputs'
def read(f):return csv.DictReader(open(f),delimiter='\t')
K='ko:K02392'
def union(c):return set().union(*(s for k,s in c if k==K))
assert union([(K,{'a'}),(K,{'a'}),('ko:K02391',{'b'})])=={'a'}
print(sys.version,'toy passed')
T={r['genome']:r for r in read(p/'taxonomy_r232.tsv')}
U=set(T)-set((p/'excluded_genomes.txt').read_text().split())
M={r['family']:r['ko'] for r in read(base/'revision/biology/results/figure3d_source_rows.tsv') if r['analysis']=='original' and r['cog']=='N' and r['habitat']=='root-adjacent'}
A={}; audit=Counter()
with gzip.open(p/'og_annot.tsv.gz','rt') as f:
 print(next(f).strip())
 for line in f:
  r=line.rstrip('\n').split('\t')
  audit[len(r),tuple(i for i,v in enumerate(r) if 'K02392' in v)]+=1
  assert r[0] not in A
  A[r[0]]=r[4]
print(audit,len(A),Counter(v for v in A.values() if 'K02392' in v),sum(v=='-' for v in A.values()))
print([(k,v,A.get(k)) for k,v in M.items() if v in (K,'ko:K02420')])
G={};missing=0
with gzip.open(p/'og_by_species.tsv.gz','rt') as f:
 for line in f:
  k,_,s=line.rstrip().split('\t')
  v=A.pop(k,None)
  missing+=v is None
  if v==K or k in M:
   assert k not in G and set(s.split(','))<=T.keys()
   G[k]=set(s.split(','))&U
print('unmatched carriers,annotations,rod',missing,len(A),sum(x==K for x in A.values()))
assert len(U)==5437 and len(M)==18 and set(M)<=G.keys()
B,C=sorted([G[k] for k in M if M[k]==K],key=len)
Q,=[G[k] for k in M if M[k]=='ko:K02420']
R=Q-B
assert list(map(len,[B,C,Q,R]))==[38,520,59,24]
O={k:s for k,s in G.items() if k not in M}
D=union((K,s) for s in O.values())
print('other families',len(O),'contributing',sum(bool(s&R) for s in O.values()))
orders=defaultdict(set);H=set()
with open('tests/P073/species.tsv','w') as f:
 for g in sorted(R):
  t=T[g];o=t['canonical_gtdb_r232_classification'].split(';')[3]
  orders[o].add(g)
  a,b=map(float,[t['checkm_completeness'],t['contamination']])
  if a>=90 and b<5:H.add(g)
  print(g,o,a,b,int(g in C),','.join(sorted(k for k in O if g in O[k])),sep='\t',file=f)
def report(n,s):print(n,len(s),'common other both neither',len((s&C)-D),len((s&D)-C),len(s&C&D),len(s-C-D))
report('total',R);report('strict',H)
for o,s in orders.items():
 report(o,s);report('omit',R-s)
