#!/usr/bin/env python3
"""Rebuild allele-power estimates after joining the archived population genome index."""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd

def summarize(T,out):
 out=Path(out);out.mkdir(exist_ok=True,parents=True)
 T.to_csv(out/'power_alleles_by_comparison.tsv',sep='\t',index=False,float_format='%.5g')
 w=T.n_pos/T.n_pos.sum();o=float((T.obs_p05*w).sum());n0=float((T.null_p05*w).sum())
 n={'allele_comparisons':len(T),'allele_species':T.genome.nunique(),'allele_positions':int(T.n_pos.sum()),'allele_observed_pct':round(100*o,2),'allele_null_pct':round(100*n0,2),'allele_bh_calls':int(T.obs_q10.sum())}
 lines=[f'comparisons {len(T)}; species {T.genome.nunique()}; positions tested {T.n_pos.sum()}; passing BH q<0.1 {T.obs_q10.sum()}',f'share with P<0.05: observed {o:.4f}, with random signs {n0:.4f}']
 rng=np.random.default_rng(3);gs=T.genome_index.unique()
 # Sufficient weighted sums reproduce resampling whole species with all their contrasts.
 weighted=T.copy()
 for c in ['obs_p05','null_p05']+[f'p05_d{d}' for d in [.05,.1,.2,.3,.5]]:weighted[c]*=weighted.n_pos
 G=weighted.groupby('genome_index').sum(numeric_only=True).loc[gs]
 for d in [.05,.1,.2,.3,.5]:
  pw=float((T[f'p05_d{d}']*w).sum());est=(o-n0)/(pw-n0)
  draws=rng.choice(len(gs),size=(2000,len(gs)))
  a=(G.obs_p05-G.null_p05).to_numpy();b=(G[f'p05_d{d}']-G.null_p05).to_numpy()
  bs=a[draws].sum(axis=1)/b[draws].sum(axis=1);lo,hi=np.percentile(bs,[2.5,97.5])
  bh=float((T[f'q10_f0.01_d{d}']*w).sum())
  key='allele_delta_'+str(d).replace('.','_')
  n.update({key+'_power_pct':round(100*pw),key+'_estimate_pct':round(100*est,2),key+'_low_pct':round(100*lo,2),key+'_high_pct':round(100*hi,2),key+'_bh_pct':round(100*bh)})
  lines.append(f'delta {d}: P<0.05 for {pw:.3f}; BH {bh:.3f}; share {est:.4f} (95% {lo:.4f} to {hi:.4f})')
 for label,g in [('6 to 8 sites',T[T.n_sites_max<=8]),('9 or more sites',T[T.n_sites_max>=9])]:
  ww=g.n_pos/g.n_pos.sum();lines.append(f'{label}: comparisons {len(g)}, positions {g.n_pos.sum()}, power delta 0.2 {(g["p05_d0.2"]*ww).sum():.3f}, BH {(g["q10_f0.01_d0.2"]*ww).sum():.3f}')
 (out/'power_alleles_summary.txt').write_text('\n'.join(lines)+'\n')
 (out/'allele_numbers.json').write_text(json.dumps(n,indent=2)+'\n')
 print('\n'.join(lines))

def soil_comparisons(T,M,excluded):
 if M.genome_index.duplicated().any():raise ValueError('Duplicate allele genome index')
 merged=T.merge(M,on='genome_index',how='left',validate='many_to_one')
 if merged.genome.isna().any():raise ValueError('Unresolved allele comparison genome')
 return merged[~merged.genome.isin(excluded)].copy()

if __name__=='__main__':
 I,R=map(Path,sys.argv[1:]);M=pd.read_csv(I/'allele_genome_index.tsv',sep='\t')
 T=pd.read_csv(I/'allele_power_all_catalogue.tsv',sep='\t')
 excluded=set((I/'excluded_genomes.txt').read_text().split())
 summarize(soil_comparisons(T,M,excluded),R)
