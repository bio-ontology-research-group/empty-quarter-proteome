import pandas as pd,numpy as np
s=pd.read_table('sample.tsv',index_col=0).query('C==0')
b=s[s.x==1]
print(b.order.value_counts().get('missing',0))
z=pd.read_table('../P108/bins.tsv',index_col=0).loc[b.index]
assert len(z)==123 and sum(z.C>0)==51
a=s[['x','size','contamination','completeness','km_all']]
x=(a-a.groupby(s.stratum).transform('mean')).values
r=np.random.default_rng(109)
r.normal(size=(30,4))
r.multinomial(176,np.ones(176)/176,5000)
idx,n=pd.factorize(s.order,sort=True)
assert len(n)==168
def solve(w):
 y=x*np.sqrt(w[idx,None])
 return np.linalg.lstsq(y[:,:4],y[:,4],rcond=None)[0][0]
print(solve(np.ones(168)),np.percentile([solve(w) for w in r.multinomial(168,np.ones(168)/168,5000)],[2.5,97.5]))
