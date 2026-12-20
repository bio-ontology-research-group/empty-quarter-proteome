import pandas as pd,numpy as np,sys
print(sys.version,pd.__version__,np.__version__)
A,B,C,D=['ko:'+k for k in ('K06718','K00836','K06720','K10674')]
def match(w,s,a=A,b=B,strict=False):
 def check(i,k):
  j=-i if s=='+' else i
  if j not in w:return False
  st,ko=w[j]
  return st==s and (ko==k if strict else k in ko.split(','))
 return check(2,a) and check(1,b)
assert match({2:('-',A),1:('-',B)},'-') and match({-2:('+',A),-1:('+',B)},'+')
assert not match({2:('+',A),1:('-',B)},'-') and not match({1:('-',B)},'-')
p=pd.read_table('../P041/counts.tsv',index_col=0)
x=pd.read_table('../P040/windows',keep_default_na=False)
rows=[]
for (g,c,i),h in x.groupby(['genome','contig','focal_index']):
 w={r.offset:(r.strand,r.ko) for r in h.itertuples()}
 s,k=w[0]
 if C not in k.split(',') or p.at[g,'c']!=1:continue
 assert (set(w)==set(range(-5,6)))==bool(p.at[g,'full'])
 if not p.at[g,'full']:continue
 assert any(D in ko.split(',') for st,ko in w.values())==bool(p.at[g,'local'])
 rows.append([g,c,i,match(w,s),match(w,s,B,A),k==C and match(w,s,strict=True)])
 if len(rows)==1:print(rows,w)
v=pd.DataFrame(rows,columns='genome contig idx abc bac exact'.split()).set_index('genome').join(p)
assert v.index.is_unique and len(v)==sum((p.c==1)&(p.full==1))
v.to_csv('results.tsv',sep='\t')
t=v[v.local==0]
for k,h in [('primary',t),('local',v[v.local>0]),('else',t[t.d>0]),('none',t[t.d==0]),('quality',t[t.pass90==1])]:
 print(k,len(h),h.order.nunique(),h.abc.sum(),h.bac.sum(),h.exact.sum())
a=t.groupby('order').abc.agg(['sum','size'])
a['omit']=(t.abc.sum()-a['sum'])/(len(t)-a['size'])
a.to_csv('orders.tsv',sep='\t')
r=np.random.default_rng(64).choice(a[['sum','size']].values,size=(20000,len(a)),axis=0).sum(axis=1)
print(t.abc.mean(),a.omit.min(),a.omit.max(),np.percentile(r[:,0]/r[:,1],[2.5,97.5]))
