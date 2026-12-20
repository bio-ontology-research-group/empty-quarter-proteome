"""Blocked geographic refits conditional on the fixed species catalogue."""
import os,sys,time,inspect,warnings,gzip,functools
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import false_discovery_control as bh
from scipy import sparse
from scipy.special import stdtr
root=Path(os.environ.get('EQ_ROOT','../current/analysis')).resolve()
rev=root/'revision'
sys.path[:0]=[str(rev/'batch'),str(rev/'null')]
import refit as b
from full_robust import load_inputs,phenotype_fit,fit_sparse
import stability as st
out=Path('fits');out.mkdir(exist_ok=True)
keys=['RS','RD','DS','km']
D,A,n,excluded=b.load()
n=pd.Index(n)
A[:,n.isin(excluded)]=0
km=D.groupby('site').transect_km.mean().sort_values()
regions=dict(zip(['west','middle','east'],np.split(km.index.to_numpy(),[20,40])))
assert len(km)==59 and len(D)==546 and len(excluded)==1
for name,t in regions.items():
 assert len(t)>=19 and set(t).isdisjoint(km.index.difference(t))
if not Path('folds.tsv').exists():
 pd.DataFrame({'km':km,'region':[next(name for name,v in regions.items() if s in v) for s in km.index]}).to_csv('folds.tsv',sep='\t')
T=st.T
ix=n.get_indexer(T.index);assert min(ix)>=0
quality=T.index.isin((Path('excl_pass90.txt')).read_text().split())
with np.load('refined.npz') as z:
 assert np.array_equal(n,z['genomes']) and np.array_equal(D.sample_id,z['samples'])
 refined=z['matrix']
man=pd.read_table(b.INPUTS/'library_batches.tsv').query('assay=="shotgun" and not is_control').drop_duplicates('library_id').set_index('library_id').reindex(D.sample_id)
D['kit']=(man.extraction_kit.fillna('not recorded')+' | '+man.library_kit.fillna('not recorded')+' | run '+man.run_number.astype('Int64').astype(str).replace('<NA>','unknown')).fillna('not recorded').to_numpy()
D['known']=man.extraction_kit.notna().to_numpy()
def inputs():
 global g,X,ids,mi,trees
 g,_,X,names,mi,trees=load_inputs(b.INPUTS)
 ids=pd.Index(names)
 assert g.index.equals(T.index) and X.shape==(len(T),125798) and ids.is_unique
 st.transform=functools.lru_cache(maxsize=16)(st.transform)
def partition(region,side):
 mask=D.site.isin(regions[region])
 return D[mask if side=='test' else ~mask]
def raw(w,key,mode='base'):
 a=refined if mode=='refined' else A
 if mode.startswith('trip'):w=w[w.trip!=mode]
 if mode=='exact':w=w[w.batch_status=='complete']
 if mode=='known':w=w[w.known]
 if key=='km':
  if mode=='exact':
   winner=w.groupby(list(b.COV)).size().sort_values(ascending=False,kind='stable').index[0]
   w=w[w[list(b.COV)].eq(winner,axis=1).all(axis=1)]
  if mode in ('kit','known'):w=w[w.kit==w.groupby('kit').size().idxmax()]
  sites=km.index[km.index.isin(w.site)]
  m=np.stack([a[w[w.site==i].index].mean(0) for i in sites])[:,ix]
  return sites.to_numpy(),m*km.loc[sites].to_numpy()[:,None],m
 pair=b.PAIRS[keys.index(key)]
 if mode in ('kit','known'):
  groups=[]
  for _,u in w.groupby(['site','trip']):
   v=u[u.compartment.isin(pair[1:])]
   count=v.groupby('kit').compartment.agg(['size','nunique'])
   h=count[count['nunique']==2]
   if len(h):groups.append(v[v.kit==h['size'].idxmax()])
  w=pd.concat(groups)
 sites,y=b.comparison_sites(w,a,pair,mode=='exact')
 y=y[:,ix]
 return sites,np.nan_to_num(y),np.isfinite(y).astype(float)
def prefs(data,key,draw=None,distinct=False,hq=False):
 sites,y,m=data
 weights=np.ones(len(sites)) if draw is None else pd.Series(draw).value_counts().reindex(sites,fill_value=0).to_numpy(float)
 den=weights@m
 count=((weights>0).astype(float) if distinct else weights)@(m>0)
 with np.errstate(divide='ignore',invalid='ignore'):val=(weights@y)/den
 count[T.index.isin(excluded)]=0
 if hq:count[quality]=0
 col=key+'_all'
 return pd.DataFrame({col:val,col+'_n':count,col+'_nsite':count},index=T.index)
def two(p,key,return_full=False):
 col=key+'_all'
 ok=(p[col+'_n']>=10)&p[col].notna()
 empty=np.zeros(len(ids),dtype=np.int8)
 if sum(ok)<10 or T.loc[ok,'stratum'].nunique()<3:
  if return_full:raise ValueError((key,sum(ok)))
  return empty
 idx,groups,y,C,(_,lam,Z,it,yr,Q)=st.models(p,key)
 if len(idx)-max(groups)<6:
  if return_full:raise ValueError('insufficient degrees of freedom')
  return empty
 t,df,gs,ng=st.test(y,groups,C,X[idx])
 row,c=gs.nonzero()
 j=np.flatnonzero(np.bincount(c[gs.data<ng[row]],minlength=len(t))>=3)
 if not len(j) and not return_full:return empty
 q=bh(2*stdtr(df,-abs(t[j])))
 a=X[it][:,j]
 cnt=np.asarray(a.sum(0)).ravel()
 B=(Z@a).astype(float)
 proj=B.T@Q
 ss=np.asarray(B.power(2).sum(0)).ravel()-(proj**2).sum(1)
 xy=B.T@yr-proj@(Q.T@yr)
 r=np.clip(xy/np.sqrt(np.maximum(ss,1e-12)*(yr@yr)),-.999999,.999999)
 fin=(cnt>=5)&(len(it)-cnt>=5)&(ss>=1e-8)
 dt=len(yr)-4
 tt=r*np.sqrt(dt/(1-r*r))
 qt=np.full(len(j),np.nan)
 if fin.any():qt[fin]=bh(2*stdtr(dt,-abs(tt[fin])))
 both=j[(q<.05)&(qt<.05)&(t[j]*tt>0)]
 empty[both]=np.sign(t[both])
 if not return_full:return empty
 result=pd.DataFrame(index=ids)
 for name,values in [('t',t[j]),('q',q),('tree',tt),('tq',qt),('carriers',cnt)]: result.loc[ids[j],name]=values
 result['both']=empty
 result['species']=len(idx)
 result['lambda']=lam
 return result
def full(data,key,mode,seed):
 p=prefs(data,key,hq=mode=='quality')
 # Retain unavailable contrasts as explicit zero-coverage rows.
 ok=(p[key+'_all_n']>=10)&p[key+'_all'].notna()
 if sum(ok)<10 and T[ok].stratum.nunique()==sum(ok):
  res=pd.DataFrame(np.nan,index=ids,columns='t q tree tq carriers lambda perm pq'.split())
  res['species']=int(sum(ok))
  res['both']=0
  res['testable']=False
  res['hit']=0
  return res
 res=two(p,key,True)
 sites,y,m=data
 rng=np.random.default_rng(seed)
 w=np.stack([np.bincount(r,minlength=len(sites)) for r in rng.integers(len(sites),size=(200,len(sites)))]).astype(float)
 with np.errstate(divide='ignore',invalid='ignore'),warnings.catch_warnings():
  warnings.simplefilter('ignore')
  se=pd.Series(np.nanstd((w@y)/(w@m),axis=0,ddof=1),index=T.index)
 Y,G,names,nt,scale,mix=phenotype_fit(key,g,p,X,ids,mi,trees,se,rng,1000)
 t,pv,draws=fit_sparse(Y,G)
 valid=np.isfinite(pv)
 res.loc[names,'perm']=t
 res.loc[names[valid],'pq']=bh(pv[valid])
 res['testable']=res.tq.notna()&res.pq.notna()
 res['hit']=np.where((res.pq<.05)&(res.perm*res.both>0),res.both,0)
 return res
def fit(job):
 region,side,key,mode=job
 name='-'.join(job)
 file=out/(name+'.tsv.gz')
 if file.exists():return
 start=time.time()
 w=partition(region,side)
 seed=20261220+1000*list(regions).index(region)+100*keys.index(key)+10*(side=='test')+['base','exact','quality'].index(mode)
 res=full(raw(w,key,mode),key,mode,seed)
 res.to_csv(file.with_suffix('.partial'),sep='\t',index_label='family',compression={'method':'gzip','compresslevel':1})
 file.with_suffix('.partial').replace(file)
 print(name,len(w),res.species.iloc[0],res.testable.sum(),(res.hit!=0).sum(),round(time.time()-start,1),flush=True)
if __name__=='__main__':
 import multiprocessing as mp
 inputs()
 jobs=[(r,'train',k,m) for m in ['base','exact','quality'] for r in regions for k in keys]
 with mp.get_context('fork').Pool(5) as pool:list(pool.imap_unordered(fit,jobs))
