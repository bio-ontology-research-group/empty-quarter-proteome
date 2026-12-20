import pandas as pd,numpy as np,collections
b=pd.read_csv('pairs.tsv',sep='\t')
assert len(b)>=25 and b.order.nunique()>=8 and b.family.nunique()>=5
h=collections.defaultdict(list)
for l in open('all.dom'):
 if not l.startswith('#'):
  a=l.split()
  h[a[0]].append((int(a[17]),int(a[16])-int(a[15])+1))
def diff(k):
 x,y=sorted(h[k])
 return x[1]-y[1]
for c in ['target','control']:b[c+'Span']=b[c].map(diff)
b['difference']=b.targetSpan-b.controlSpan
b.to_csv('results.tsv',index=False,sep='\t')
o=b.groupby('order')[['targetSpan','controlSpan','difference']].mean()
print(o,o.mean())
print(np.percentile(np.random.default_rng(94).choice(o.difference,(10000,len(o))).mean(1),[2.5,97.5]))
print('family mean',b.groupby('family').difference.mean().mean())
for c in ['order','family']:
 vals=[b[b[c]!=k].groupby('order').difference.mean().mean() for k in b[c].unique()]
 print(c,min(vals),max(vals))
m=b[b.distance<=b.distance.quantile(.75)]
print('closer',len(m),m.groupby('order').difference.mean().mean())
