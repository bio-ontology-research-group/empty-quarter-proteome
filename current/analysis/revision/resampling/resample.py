"""Weighted bootstrap and stricter distinct-site eligibility, same site draws."""
import numpy as np,pandas as pd,sys,os,multiprocessing as mp,gzip
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
o=Path(__file__).resolve().parent
sys.path.insert(0,str(o.parent/'null'))
import stability as st
from scipy import sparse
z=st.z
u=z[z.index('z = np.load'):z.index("os.makedirs(f'{W}/in")]
u=u.replace("= n\nsm =", "= np.isfinite(np.array([v for v in cache.values() if v is not None])).sum(0)\nsm =").replace('= (M > 0).sum(0)', '= (M[np.unique(draw,return_index=True)[1]] > 0).sum(0)')
assert u.count('cache.values()')==1
script=compile(u,'unique','exec')
def boot(draw):
 env=dict(np=np,pd=pd,sp=sparse,os=os,IN=str(st.d),DRAW=draw)
 exec(script,env)
 unique=env['out'].set_index('mag').reindex(st.T.index)
 p=st.make(draw)
 res=[]
 for key,t in orig.groupby('variable'):
  col=key+'_all';ncol=col+('_nsite' if key=='km' else '_n')
  assert (unique[ncol]<=p[ncol]).all()
  np.testing.assert_allclose(p[col],unique[col],equal_nan=True)
  for defn,v in [('distinct',unique),('weighted',p)]:
   model=st.models(v,key,grid=(1.,.95,.9,.8,.7,.5,.3))
   j,ts,lam=st.fit(X,model)
   sign=np.zeros(len(ts));sign[j]=np.sign(ts[j])
   idx=ix.get_indexer(t.family)
   assert min(idx)>=0
   yes=sign[idx]==np.sign(t.screen_t.to_numpy())
   if draw==0:
    print(key,len(model[0]),lam,len(j),yes.sum(),len(t),np.nanmax(abs(p[col]-st.P[col])),flush=True)
    if defn=='weighted':
     ids,est,_=st.fit(X,st.models(st.P.reindex(st.T.index),key,grid=(1.,.95,.9,.8,.7,.5,.3)))
     print('original',len(ids),len(set(ids)&set(idx)),flush=True)
     assert len(ids)==len(t) and set(ids)==set(idx)
   res.append([draw,key,defn,len(model[0]),lam,len(j),''.join(map(str,yes.astype(int)))])
 print(draw,[(a[1],a[2],a[3],a[5]) for a in res],flush=True)
 return res
if __name__=='__main__':
 orig=pd.read_table(st.study/'results/habitat_marker_candidates.tsv.gz')
 rows=[];ptr=[0];names=[]
 with gzip.open(st.d/'og_by_species.tsv.gz','rt') as f:
  for line in f:
   name,_,lst=line.strip().split('\t')
   carriers=[st.mi[m] for m in lst.split(',') if m in st.mi]
   if len(carriers)<20:continue
   names.append(name);rows.extend(carriers);ptr.append(len(rows))
 X=sparse.csc_matrix((np.ones(len(rows),np.float32),rows,ptr),shape=(len(st.T),len(names)))
 ix=pd.Index(names)
 print(X.shape,len(orig),flush=True)
 data=boot(0)
 with ProcessPoolExecutor(int(os.getenv('JOBS',8)),mp_context=mp.get_context('fork')) as pool:
  for draw in pool.map(boot,range(1,101)):data.extend(draw)
 pd.DataFrame(data,columns='draw variable definition eligible lambda two_test supported'.split()).to_csv(o/'draws.tsv',sep='\t',index=False)
