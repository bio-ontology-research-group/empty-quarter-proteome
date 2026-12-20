from pathlib import Path
import numpy as np,pandas as pd,sys,subprocess
from scipy.stats import false_discovery_control
d=Path(__file__).resolve().parent
sys.path.insert(0,str(d.parent/'batch'))
import refit as r
from full_robust import load_inputs,phenotype_fit,fit_sparse
s=d.parents[1]/'sorting_draft'
v,a,n,e=r.load()
g,p,x,f,mi,phylos=load_inputs(s/'inputs')
assert len(e)==1
for key,trips in [('odd',['trip1','trip3','trip5']),('even',['trip2','trip4'])]:
 o=d/key;o.mkdir(exist_ok=True)
 w=v[v.trip.isin(trips)]
 print(key,len(w),w.site.nunique(),flush=True)
 q=pd.DataFrame(index=pd.Index(n,name='mag'));se=q.copy()
 for pair in r.PAIRS:
  k=pair[0]
  sites,y=r.comparison_sites(w,a,pair,False)
  q[k+'_all']=r.average_finite(y)
  q[k+'_all_n']=np.isfinite(y).sum(0)
  boot=np.random.default_rng(4242).integers(len(y),size=(200,len(y)))
  se['se_'+k]=np.nanstd(np.stack([r.average_finite(y[b]) for b in boot]),axis=0,ddof=1)
 km=w.groupby('site').transect_km.mean().sort_values()
 mat=np.vstack([a[w[w.site==i].index].mean(0) for i in km.index])
 def position(b):
  with np.errstate(divide='ignore',invalid='ignore'):
   return (mat[b]*km.to_numpy()[b,None]).sum(0)/mat[b].sum(0)
 q['km_all']=position(np.arange(len(km)))
 q['km_all_nsite']=(mat>0).sum(0)
 boot=np.random.default_rng(4242).integers(len(km),size=(200,len(km)))
 se['se_km']=np.nanstd(np.stack([position(b) for b in boot]),axis=0,ddof=1)
 q=q.drop(list(e))
 q.to_csv(o/'q4_species_pref.tsv',sep='\t')
 se.to_csv(o/'se.tsv',sep='\t')
 for file in ['og_by_species.tsv.gz','taxonomy_r232.tsv','genome_traits.tsv']:
  if not (o/file).exists():(o/file).symlink_to('../../../sorting_draft/inputs/'+file)
 subprocess.run([sys.executable,s/'habitat_markers.py',o,o/'screen','--perm','0','--splits','0','--cov','completeness,contamination,size','--cov-both'],check=True)
 text=(s/'tree_markers.py').read_text().replace('    for a in range(0, len(idx), 4000):','    Ms = [sp.csr_matrix(M) for M in Ms]\n    for a in range(0, len(idx), 4000):')
 subprocess.run([sys.executable,'-c',text,o,s/'inputs/bac120.tree',s/'inputs/ar53.tree',o/'screen.tsv.gz',o/'tree'],check=True)
 q['km_all_n']=q.km_all_nsite
 rng=np.random.default_rng(17)
 for k in ['RS','RD','DS','km']:
  Y,G,ids,nt,scale,mix=phenotype_fit(k,g,q,x,f,mi,phylos,se['se_'+k],rng,1000)
  print(k,nt,len(ids),scale,mix,flush=True)
  t,pv,b=fit_sparse(Y,G)
  adj=np.full_like(pv,np.nan);valid=np.isfinite(pv)
  adj[valid]=false_discovery_control(pv[valid])
  pd.DataFrame(dict(family=ids,t=t,p=pv,q=adj,draws=b)).to_csv(o/f'robust_{k}.tsv.gz',index=False,sep='\t')
