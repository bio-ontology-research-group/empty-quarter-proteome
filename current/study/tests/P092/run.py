import pandas as pd,numpy as np,sys
print(sys.version,pd.__version__,np.__version__)
def part(d,n):
 k=n.sum(0).argmax()
 return d.mean(0)[k],d.mean(0).sum()-d.mean(0)[k]
assert np.allclose(part(np.array([[.5,0],[.5,.5]]),np.array([[2,0],[1,1]])),(.5,.25))
from subprocess import run
run([sys.executable,'../P058/pilot.py'],check=True)
w=pd.read_csv('../P058/window.gz',sep='\t',header=None,quoting=3,keep_default_na=False)
idx={(g,c,i):(s,f,p,e-b+1) for g,c,i,b,e,s,_,f,_,_,_,_,_,_,p,_ in w.itertuples(index=False,name=None)}
a=pd.read_csv('../P058/copies.tsv',sep='\t',quoting=3)
a=a[a.strict & a.full & a.g.isin(pd.read_csv('../P058/genomes.csv').g)].copy()
a[['strand2','partner','pf2','bp']]=[idx[x.g,x.c,x.i+(1 if x.strand=='+' else -1)] for x in a.itertuples()]
same=a.strand.eq(a.strand2)
h=same & a.pf2.eq('Usp')
assert a.hit.eq(h).all() and not a.partner[h].isin(['','-']).any()
print(a.groupby('f').hit.agg(['size','sum']),a[same & a.pf2.eq('-')].f.value_counts())
assert a.groupby('f').hit.sum().tolist()==[1,87] and a.groupby('f').size().tolist()==[247,207]
assert a.g.nunique()==197 and a.order.nunique()==39
a.to_csv('pairs.tsv',sep='\t',index=False)
keys=sorted(a.partner[h].unique())
print(a[h].groupby(['partner','f']).agg({'order':'nunique','gene':'size'}).to_string())
def matrices(hit):
 z=pd.get_dummies(a.partner.where(hit),dtype=float).reindex(columns=keys,fill_value=0)
 n=z[a.f].groupby(a.order).sum()
 u=z.groupby([a.order,a.g,a.f]).mean()
 d=(u.xs(True,level=2)-u.xs(False,level=2)).groupby(level=0).mean()
 assert d.index.equals(n.index) and not d.isna().any().any()
 return d.values,n.values
d,n=matrices(h)
k=n.sum(0).argmax()
print('main',keys[k],part(d,n),d.mean(0)[k]/d.sum()*len(d),'positive orders total,top,residual',sum(d.sum(1)>0),sum(d[:,k]>0),sum(np.delete(d,k,axis=1).sum(1)>0))
assert sum(d.sum(1)>0)>=10
np.savetxt('orders.tsv',d,delimiter='\t',header='\t'.join(keys))
loo=[];oos=[]
for j in range(len(d)):
 m=np.arange(len(d))!=j
 x,y=part(d[m],n[m])
 loo.append(x/(x+y))
 i=n[m].sum(0).argmax()
 oos.append(d[j,i])
print('held out',np.mean(oos)/d.sum(1).mean(),'loo range',min(loo),max(loo))
rng=np.random.default_rng(92)
b=np.array([part(d[j],n[j]) for j in rng.integers(39,size=(10000,39))])
print('CI top remainder fraction',np.quantile(np.c_[b,b[:,0]/b.sum(1)],[.025,.975],axis=0))
mid=a.bp[h].median()
v=h & a.bp.between(.8*mid,1.2*mid)
print('length',mid,v.sum(),part(*matrices(v)))
