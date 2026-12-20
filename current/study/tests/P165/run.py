import gzip,sys,pandas as pd
from collections import defaultdict,Counter
print(sys.version,pd.__version__)
a,b,c='ko:K06718 ko:K00836 ko:K06720'.split()
def hits(d):
 for (t,i),(s,k,f) in d.items():
  if k!=c:continue
  assert s in '+-'
  j=1 if s=='-' else -1
  if all(d.get((t,i+j*n),())[:2]==(s,l) for n,l in [(1,b),(2,a)]):yield f
for s,j in [('+',1),('-',-1)]:
 for labels,ok in [([a,b,c],True),([b,a,c],False),([a,b,c+',x'],False)]:
  assert bool(list(hits({('t',i*j):(s,k,'f') for i,k in enumerate(labels)})))==ok
T=pd.read_table('../P105/model.tsv',usecols=['mag','x','order','stratum','completeness','contamination'],index_col=0).query('x==0')
assert len(T)==3148 and set(T.index)==set(pd.read_csv('coverage',sep=' ',header=None)[0])
data=defaultdict(dict)
C=set();P=set()
for line in gzip.open('bins.gz','rt'):
 r=line.rstrip('\n').split('\t')
 g,t,i=r[:3];key=t,int(i)
 assert g in T.index and key not in data[g]
 data[g][key]=r[5],r[13],r[7]
 if c in r[13].split(','):C.add(g)
 elif 'ectoine synthase' in r[10].lower():P.add(g)
print('C, product without token locus, product only genomes',len(C),len(P),len(P-C))
fam={g:set(hits(data[g])) for g in C}
print(Counter(map(len,fam.values())))
T['family']=[next(iter(fam[g])) if len(fam.get(g,()))==1 and not fam[g].intersection({"","-"}) else ('?' if g in C|P else 'none') for g in T.index]
T.to_csv('census.tsv',sep='\t')
print(T.order.value_counts().filter(regex='unknown|missing|^-$'))
for D in (T,T.query('completeness>=90 and contamination<=5')):
 print(D.groupby('family').order.agg(['size','nunique']).sort_values('size',ascending=False).head(15))
