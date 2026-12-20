"""Weighted bootstrap and stricter distinct-site eligibility, same site draws."""
import numpy as np,pandas as pd,sys,os,multiprocessing as mp,gzip
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
o=Path(__file__).resolve().parent
sys.path.insert(0,str(o.parent/'null'))
import stability as st
from scipy import sparse
z=st.z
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
 orig=orig.query("variable!='km' and rp_q<.05 and rp_t*screen_t>0")
 out=[]
 for draw in [0,301,302,303,304]:
  if draw==304:
   env=dict(np=np,pd=pd,sp=sparse,os=os,IN=str(st.d),DRAW=draw)
   exec(z[z.index('z = np.load'):z.index("os.makedirs(f'{W}/in")].replace('L = np.log10(X + ps)','L = (X>0).astype(float)'),env)
   p=env['out'].set_index('mag').reindex(st.T.index)
  else:p=st.make(draw)
  kept=set()
  for key,t in orig.groupby('variable'):
   model=st.models(p,key,grid=(1.,.95,.9,.8,.7,.5,.3))
   j,ts,lam=st.fit(X,model)
   idx=ix.get_indexer(t.family)
   yes=np.isin(idx,j)&(ts[idx]*t.screen_t.values>0)
   kept.update(t.family[yes])
   c=key+'_all'
   print(draw,key,len(model[0]),sum(abs(p.loc[p[c+'_n']>=10,c])>1),len(j),sum(yes),len(t),flush=True)
   out.extend(zip([draw]*len(t),t.family,t.variable,yes))
  print('families',len(kept),flush=True)
 pd.DataFrame(out,columns=['draw','family','variable','kept']).to_csv(o/'zeros.tsv',sep='\t',index=False)
