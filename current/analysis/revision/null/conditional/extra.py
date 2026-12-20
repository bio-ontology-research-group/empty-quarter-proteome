"""Reapply necessary priority filters to the ten observed-trait, simulated-gene catalogues."""
from pathlib import Path
import numpy as np,pandas as pd,os,sys,gzip,importlib.util
from scipy import sparse
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
o=Path(__file__).resolve().parent
sys.argv=[sys.argv[0],str(o)]
spec=importlib.util.spec_from_file_location('simulated',o.parent/'stability.py')
st=importlib.util.module_from_spec(spec);spec.loader.exec_module(st)
z=st.z
u=z[z.index('z = np.load'):z.index("os.makedirs(f'{W}/in")]
u=u.replace("= n\nsm =", "= np.isfinite(np.array([v for v in cache.values() if v is not None])).sum(0)\nsm =")
assert u.count('cache.values()')==1
def fit(i):
 if i==-1:p=pd.read_table(o/'matched.tsv',index_col=0).reindex(st.T.index)
 elif i==0:p=st.P.reindex(st.T.index)
 elif i==-2:
  p=st.P.reindex(st.T.index).copy()
  bad=(st.study/'inputs/excl_pass90.txt').read_text().split()
  p.loc[p.index.isin(bad),'RS_all']=np.nan
 else:
  env=dict(np=np,pd=pd,sp=sparse,os=os,IN=str(st.study/'inputs'),DRAW=i)
  if 101<=i<=200:
   program=z[z.index('z = np.load'):z.index("os.makedirs(f'{W}/in")].replace('1000 + DRAW','710000 + DRAW - 100').replace('i + 6','i + 10').replace('len(order), 6','len(order), 10')
  else:program=u
  exec(program,env)
  p=env['out'].set_index('mag').reindex(st.T.index)
 model=st.models(p,'RS')
 j,t,lam=st.fit(X,model)
 return [i,len(j),len(model[0]),lam,t[12705],12705 in j and t[12705]<0]
if __name__=='__main__':
 hits=pd.read_table(o.parent/'site_counts.tsv')
 assert len(hits)==460 and hits[hits.draws_returned>=90].values.tolist()==[[3,'RS','sim12705',94]]
 rows=[];ptr=[0]
 with gzip.open(o/'og_by_species.tsv.gz','rt') as f:
  for i,l in enumerate(f):
   name,_,lst=l.rstrip().split('\t')
   assert name==f'sim{i}'
   rows.extend(st.mi[m] for m in lst.split(','));ptr.append(len(rows))
 X=sparse.csc_matrix((np.ones(len(rows),np.float32),rows,ptr),shape=(len(st.T),len(ptr)-1))
 print(X.shape,fit(0),fit(-1),flush=True)
 with ProcessPoolExecutor(5,mp_context=mp.get_context('fork')) as pool:
  a=pd.DataFrame(pool.map(fit,[-2,*range(101,201),*range(311,316)]),columns=['draw','paired_tests','species','lambda','t','kept'])
 a.to_csv(o/'extra.tsv',sep='\t',index=False)
 print(a[a.draw.between(101,200)].kept.sum(),a[~a.draw.between(101,200)])
