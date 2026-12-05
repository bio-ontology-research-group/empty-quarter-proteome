import sys,json
from pathlib import Path
import numpy as np,pandas as pd
R=Path(sys.argv[2]);T=pd.read_csv(sys.argv[1],sep='\t');T=T[T.genome!='V42PRr2__single_SemiBin_33'];T.to_csv(R/'power_by_genome.tsv',sep='\t',index=False)
rng=np.random.default_rng(20261205);rows=[]
for label,t in [('all',T),*list(T.groupby('contrast'))]:
 w=t.n_genes/t.n_genes.sum();o=(t.obs_p05*w).sum();n=(t.null_p05*w).sum();power=(t['p05_d1.0']*w).sum();pi=max(0,(o-n)/(power-n));v=t.assign(excess=(t.obs_p05-t.null_p05)*t.n_genes,signal=(t['p05_d1.0']-t.null_p05)*t.n_genes).groupby('genome')[['excess','signal']].sum().to_numpy();draw=v[rng.integers(len(v),size=(5000,len(v)))].sum(axis=1);ci=np.quantile(np.maximum(0,draw[:,0]/draw[:,1]),[.025,.975]);rows.append(dict(contrast=label,genomes=t.genome.nunique(),comparisons=len(t),gene_tests=t.n_genes.sum(),observed=o,null=n,power_2fold=power,inferred_share=pi,ci_low=ci[0],ci_high=ci[1]))
pd.DataFrame(rows).to_csv(R/'population_gene_summary.tsv',sep='\t',index=False)
print(pd.DataFrame(rows).to_string(index=False));print('6-8 sites',len(T[T.n_sites<=8]));print('>=10 sites',len(T[T.n_sites>=10]),T[T.n_sites>=10].genome.nunique(),T[T.n_sites>=10].n_genes.sum())
