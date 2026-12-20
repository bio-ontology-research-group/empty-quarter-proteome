from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy.stats import false_discovery_control
d=Path(__file__).resolve().parent
sys.path.insert(0,str(d.parent/'batch'))
from full_robust import load_inputs,phenotype_fit,fit_sparse
s=d.parents[1]/'sorting_draft'
g,p,x,f,mi,phylos=load_inputs(s/'inputs')
se=pd.read_table(s/'results/rp_validation/species_pref_se.tsv.gz').set_index('mag')
bad=set((d/'mag_exclusion_union.txt').read_text().split())|set((s/'inputs/excluded_genomes.txt').read_text().split())
assert len(bad)==388 and bad<=set(g.index)
p=p.loc[~p.index.isin(bad)].copy()
p['km_all_n']=p.km_all_nsite
rng=np.random.default_rng(17)
for k in ['RS','RD','DS','km']:
 Y,G,ids,n,scale,mix=phenotype_fit(k,g,p,x,f,mi,phylos,se['se_'+k],rng,1000)
 print(k,n,len(ids),scale,mix,flush=True)
 t,pv,b=fit_sparse(Y,G)
 q=np.full_like(pv,np.nan);v=np.isfinite(pv)
 q[v]=false_discovery_control(pv[v])
 pd.DataFrame(dict(family=ids,t=t,p=pv,q=q,draws=b)).to_csv(d/f'robust_{k}.tsv.gz',index=False,sep='\t')
 print(k,(q<.05).sum(),flush=True)
