import sys
from pathlib import Path
import pandas as pd,numpy as np
I,O=map(Path,sys.argv[1:]);O.mkdir(exist_ok=True,parents=True);excluded=set((I/'excluded_genomes.txt').read_text().split());D=pd.read_csv(I/'mutation_site_level.tsv',sep='\t');D=D[~D.genome.isin(excluded)];D=D[(D.analysis_tier=='main')&(D.region_set=='SI')];rows=[]
for (contrast,metric),g in D.groupby(['contrast','metric']):
 rng=np.random.default_rng(20261205);arr=[x['diff'].to_numpy() for _,x in g.groupby('genome')];means=g.groupby('genome')[['val_comp1','val_comp2','diff']].mean();boot=[]
 for b in range(2000):
  draw=rng.integers(len(arr),size=len(arr));boot.append(np.mean([rng.choice(arr[j],size=len(arr[j]),replace=True).mean() for j in draw]))
 lo,hi=np.quantile(boot,[.025,.975]);rows.append(dict(contrast=contrast,metric=metric,genomes=len(arr),sites=g.site.nunique(),mean_comp1=means.val_comp1.mean(),mean_comp2=means.val_comp2.mean(),difference=means['diff'].mean(),ci_low=lo,ci_high=hi))
T=pd.DataFrame(rows);T.to_csv(O/'mutation_contrasts.tsv',sep='\t',index=False);print(T.to_string(index=False))
U=pd.read_csv(I/'mutation_profile_summary.tsv.gz',sep='\t');U=U[~U.genome.isin(excluded)];print('profiles',len(U),'species',U.genome.nunique(),'rare variants',U.rare_variants_total.sum())
pd.DataFrame([dict(profiles=len(U),species=U.genome.nunique(),rare_variants=int(U.rare_variants_total.sum()))]).to_csv(O/'mutation_counts.tsv',sep='\t',index=False)
