import csv,collections as C,statistics as S
def read(p):return csv.DictReader(open(p),delimiter='\t')
T={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in read('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
G=C.defaultdict(list)
for r in read('../P210/loci'):
 if r['offset']=='0':
  assert r['family']==r['focal_family']
  G[r['genome']].append((r['family'].split('::')[1][:3],r['contig'],int(r['index'])))
def edge(a,b):return '?' if a[1]!=b[1] else str(int(abs(a[2]-b[2])==1))
a,b,c,d=[('',x,i) for x,i in [('x',1),('x',2),('x',4),('z',1)]]
assert [edge(a,x) for x in [b,c,d]]==['1','0','?'] and edge(b,a)=='1'
O=C.defaultdict(list)
N=C.Counter()
with open('edges.tsv','w') as f:
 for g,v in sorted(G.items()):
  if sorted(x[0] for x in v)!=['F27','F33','V30']:continue
  F,R,M=sorted(v)
  y=edge(R,F)+edge(R,M)+edge(F,M)
  N[y]+=1
  if '?' not in y:O[T[g]].append(y)
  print(g,T[g],y,*sorted(v),sep='\t',file=f)
print(N,N.total(),sum(map(len,O.values())),len(O))
assert all(len(t)>3 for t in O)
for i in range(3):
 n=sum(v for y,v in N.items() if y[i]=='1')
 print(i,sum(y[i]=='1' for l in O.values() for y in l),S.mean(S.mean(int(y[i]) for y in l) for l in O.values()),n,n+sum(v for y,v in N.items() if y[i]=='?'))
