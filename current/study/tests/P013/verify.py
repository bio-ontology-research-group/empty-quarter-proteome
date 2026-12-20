import pandas as pd,numpy as np
from pathlib import Path
r=Path('../../../analysis/revision/discovery')
lib=pd.read_table(r/'results/library.tsv')
genome=pd.read_table(r/'raw/cds.tsv').ct.str.partition(':')[0]
lab=set(pd.read_table('labels.tsv',header=None)[0])
m=pd.read_table(r/'results/matches.tsv',header=None)
reads=pd.DataFrame({t:sum(np.load(r/'raw/rna'/(k+'.npy')) for k in lib.run_accession[lib.time.isin(ts)]) for t,ts in enumerate([[0],[55],[3,6,12]])})
def calc(i,j,w):
 x,y=[reads.loc[u].groupby(genome.loc[u].values).sum() for u in [i,j]]
 y=y/w
 for t in (0,1):
  z=pd.concat([x[t],y[t],x[2],y[2]],axis=1).dropna()
  a,b,c,d=z.values.T
  good=(a*d+b*c)>0
  print(len(z),good.sum(),np.average((a*d)[good],weights=1/z.sum(axis=1).values[good])/np.average((b*c)[good],weights=1/z.sum(axis=1).values[good]))
for j in (1,0):
 k=m[~m.loc[:,j:].isin(lab).any(axis=1)]
 calc(k[0],k.loc[:,1:].values.flatten(),5)
u=set(m.loc[:,1:].values.flatten())
calc(sorted(u-lab),sorted(u&lab),1)
a,b=np.loadtxt('pairs.tsv',int).T
assert set(a)<=u&lab and set(b)<=u-lab and len(set(b))==len(a)
calc(b,a,1)
for label,ref,oth in [('full',sorted(u-lab),sorted(u&lab)),('matched',b,a)]:
 x,y=[reads.loc[i].groupby(genome.loc[i].values).sum() for i in [ref,oth]]
 rng=np.random.default_rng(13013)
 if label=='full':rng.integers(96,size=(10000,96))
 for t in (0,1):
  z=pd.concat([x[t],y[t],x[2],y[2]],axis=1).dropna()
  i,j,k,l=z.values.T
  n=np.maximum(1,i+j+k+l)
  if t==0:ix=rng.integers(len(n),size=(10000,len(n)))
  print(label,t,np.quantile((i*l/n)[ix].sum(1)/(j*k/n)[ix].sum(1),[.00625,.99375]))
