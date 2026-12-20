import pandas as pd,numpy as np,sys
from pathlib import Path
print(sys.version,pd.__version__,np.__version__)
def estimate(z):
 a,b,c,d=z.T
 n=np.maximum(1,z.sum(1))
 return (a*d/n).sum()/(b*c/n).sum()
assert estimate(np.array([[2,1,1,1]]))==2 and estimate(np.array([[2,1,4,2]]))==1
r=Path('../../../analysis/revision/discovery')
t=pd.read_table(r/'raw/cds.tsv')
ids=t.ct+'_'+(t.groupby('ct').cumcount()+1).astype(str)
p=np.loadtxt(r/'results/matches.tsv',int)
assert (t.full.values[p]==1).all() and not t.hasX.values[p].any()
assert (t.hydro.values[p]==[1,0,0,0,0,0]).all()
targets=set(pd.read_table('../P008/ng.tsv',header=None)[1])
assert targets<=set(ids)
hits=ids.isin(targets).values[p]
drop=hits.any(1)
print(hits[:,0].sum(),hits[:,1:].any(1).sum(),drop.sum())
assert set(ids.values[p[:,0]])==set(open('../P008/matched.ids').read().split())
pd.DataFrame(ids.values[p][drop]).to_csv('excluded.tsv',sep='\t',header=False,index=False)
m=t.ct.str.split(':').str[0].values[p]
assert (m==m[:,[0]]).all()
names,g=np.unique(m[:,0],return_inverse=True)
assert len(set(g[~drop]))>=80 and (~drop).sum()>=1800
lib=pd.read_table(r/'raw/PRJEB52014.tsv')
Y=np.stack([np.load(r/'raw/rna'/(k+'.npy'))[p] for k in lib.run_accession])
assert len(Y)==24
def data(rep):
 def pool(times):
  y=Y[lib.sample_alias.str[8].isin(list(rep))&lib.sample_alias.str[9:-2].astype(float).isin(times)].sum(0)
  return np.c_[y[:,0],y[:,1:].mean(1)]
 return np.array([np.c_[pool([i]),pool([3,6,12])] for i in [0,55]])
def group(x):
 return np.array([[np.bincount(g,col) for col in z.T] for z in x]).transpose(0,2,1)
def est(x):return [estimate(z) for z in x]
x=data('CEF')
print('original',est(group(x)))
assert np.allclose(est(group(x)),[2.54751147,3.25888453],rtol=0,atol=1e-6)
keep=group(x*(~drop)[None,:,None])
print('retained',len(set(g[~drop])),est(keep))
for rep in 'CEF':print(rep,est(group(data(rep)*(~drop)[None,:,None])))
rng=np.random.default_rng(12012)
i=np.unique(g[~drop])
print('intervals',np.quantile([est(keep[:,rng.choice(i,len(i))]) for _ in range(10000)],[.0125,.9875],axis=0))
length=np.log(t.length.values[p[:,0]])
pools=[]
for j in np.unique(g[drop]):
 a=np.where((g==j)&drop)[0]
 b=np.where((g==j)&~drop)[0]
 if len(b)<len(a):b=np.where(g==j)[0]
 pools.append((a,b))
print('affected, fallback genomes',len(pools),sum(drop[b].any() for a,b in pools))
def random_delete():
 mask=np.ones(len(g))
 for a,b in pools:
  pool=rng.permutation(b)
  for k in rng.permutation(a):
   h=pool[np.argmin(abs(length[pool]-length[k]))]
   mask[h]=0
   pool=pool[pool!=h]
 return est(group(x*mask[None,:,None]))
print('deletion reference',np.quantile([random_delete() for _ in range(2000)],[.025,.5,.975],axis=0))
