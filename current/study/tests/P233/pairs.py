import pandas as pd,numpy as np,Bio,platform
from Bio import SeqIO
from fractions import Fraction
from functools import cache
print(platform.python_version(),pd.__version__,np.__version__,Bio.__version__)
def score(w,v,a,b,c,d):
 return min(a,d)>max(w,v,b,c) or min(b,c)>max(w,v,a,d)
assert score(1,2,4,0,0,3) and not score(*([3]*6)) and not score(4,2,4,0,0,3)
s={r.id:np.frombuffer(bytes(r.seq.upper()),'S1') for r in SeqIO.parse('../P046/all.aln','fasta')}
@cache
def ident(a,b):
 x,y=s[a],s[b]
 k=(x!=b'-')&(y!=b'-')
 n=int(k.sum())
 if 10*n>=7*max((x!=b'-').sum(),(y!=b'-').sum()):
  z=Fraction(int(((x==y)&k).sum()),n)
  if z<Fraction(95,100):return z
d=pd.concat(pd.read_table('../P046/'+str(i)+'.tsv',keep_default_na=False).assign(split=i) for i in [0,1])
tax=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1]
bins=pd.read_table('../P231/bins.tsv',index_col=0)
rows=[]
for g,u in d.groupby('genome'):
 if len(u)!=2 or u.flag.any() or '?' in set(u.pair):continue
 dom,_,_,o,f=tax[g].split(';')[:5]
 if dom!='d__Bacteria' or f in ['f__','f__NA'] or o in ['o__','o__NA']:continue
 assert o[3:]==u.order.iloc[0]
 a,b=u.gene
 rows.append([g,o,f,u.split.iloc[0],bins.loc[g,'calls'],a,b,ident(a,b)])
t=pd.DataFrame(rows,columns='bin order family split calls a b identity'.split())
print(t.groupby('split').identity.agg(['size','count']))
t=t.dropna()
t.to_csv('eligible.tsv',sep='\t',index=False)
q=t[t.split==1].copy()
r=t[t.split==0]
assert set(q.order).isdisjoint(r.order)
print('orders',q.order.nunique(),r.order.nunique(),'same family orders',q[q.duplicated('family',False)].order.nunique())
out=[]
for i in q.itertuples():
 for j in r.itertuples():
  z=[i.identity,j.identity]+[ident(a,b) for a in (i.a,i.b) for b in (j.a,j.b)]
  if None not in z:out.append([i.bin,j.bin,j.order,score(*z),*z])
p=pd.DataFrame(out,columns='query ref order hit w v aa ab ba bb'.split())
p.to_csv('pairs.tsv',sep='\t',index=False)
for col,h in [('available',p),('matches',p[p.hit])]:
 q[col]=q.bin.map(h.groupby('query').order.nunique()).fillna(0).astype(int)
q['yes']=q.matches>=2
q.to_csv('queries.tsv',sep='\t',index=False)
for x in [q,q[q.calls.isin(['II','VV'])]]:
 m=x.groupby('order').yes.agg(['size','sum','mean'])
 print(m)
 print(len(x),sum(x.available>=2),x[x.available>=2].order.nunique(),x.yes.sum(),m['mean'].mean(),(m['mean'].sum()-m['mean']).div(len(m)-1).agg(['min','max']))
print(q.matches.value_counts())
