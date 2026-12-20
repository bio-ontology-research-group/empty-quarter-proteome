from pathlib import Path
import numpy as np,pandas as pd,sys,os
root=Path(os.environ.get('EQ_ROOT','../current/analysis')).resolve()
sys.path.insert(0,str(root/'revision/batch'))
import refit as b
d,a,n,e=b.load()
folder=Path(os.environ['EQ_COVERAGE'])
g=pd.Index(n)
R=np.zeros_like(a)
for i,r in d.iterrows():
 u=pd.read_table(folder/(r.sample_id+'.tsv'))
 u.columns=['genome','mean','covfrac','tmean','reads','length']
 u=u[u.genome.isin(g)]
 R[i,g.get_indexer(u.genome)]=np.where(u.covfrac>=.1,u['mean'],0.)
R[:,g.isin(e)]=0
R/=np.maximum(R.sum(axis=1,keepdims=True),1e-30)
np.savez_compressed('refined.npz',matrix=R,genomes=np.array(n,dtype=str),samples=np.array(d.sample_id,dtype=str))
print(R.shape,np.sum(R>0))
