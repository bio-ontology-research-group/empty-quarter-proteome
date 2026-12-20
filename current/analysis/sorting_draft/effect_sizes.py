#!/usr/bin/env python3
"""Descriptive within-taxonomic-family habitat differences with bootstrap intervals.

Usage: effect_sizes.py INPUT CANDIDATES FUNCTION_GROUPS OUTPUT
For each marker-variable pair, carrier minus noncarrier mean habitat preference
is computed within each informative GTDB family among test-eligible species.
The median across these strata is reported. The 95% percentile interval resamples
whole taxonomic strata (2,000 draws, seed 20261205). Compartment effects are log10
preference differences; 10**difference is the ratio of compartment enrichment
between carriers and noncarriers. Geographic effects have units km.
Function summaries first take the median across marker differences within each
stratum, then across strata; this preserves shared-stratum dependence.
"""
import sys, gzip
from pathlib import Path
import numpy as np
import pandas as pd

IN, CFILE, GFILE, OUT = sys.argv[1:]; out=Path(OUT); out.mkdir(parents=True,exist_ok=True)
Q=pd.read_csv(f'{IN}/q4_species_pref.tsv',sep='\t').set_index('mag')
traits=pd.read_csv(f'{IN}/genome_traits.tsv',sep='\t').set_index('mag')
tax=pd.read_csv(f'{IN}/taxonomy_r232.tsv',sep='\t').set_index('genome').iloc[:,-1].str.split(';',expand=True)
from taxonomy_helpers import family_strata
strata=family_strata(tax)
excluded=set((Path(IN)/'excluded_genomes.txt').read_text().split())
Q.loc[Q.index.intersection(excluded), [c for c in Q if c.endswith('_all')]]=np.nan
C=pd.read_csv(CFILE,sep='\t'); C=C[(C.rp_q<.05)&(np.sign(C.rp_t)==np.sign(C.screen_t))].copy()
keep=set(C.family); carriers={}
with gzip.open(f'{IN}/og_by_species.tsv.gz','rt') as f:
    for line in f:
        og,_,s=line.rstrip('\n').split('\t')
        if og in keep: carriers[og]=set(s.split(','))
rows=[]; per={}; rng=np.random.default_rng(20261205)
def summary(values):
    x=np.asarray(values,float); est=np.median(x)
    bs=np.median(x[rng.integers(0,len(x),(2000,len(x)))],axis=1)
    return est,*np.quantile(bs,[.025,.975])
for k in ['RS','RD','DS','km']:
    ncol=k+'_all_n' if k!='km' else 'km_all_nsite'
    eligible=Q.index[(Q[ncol]>=10)&Q[k+'_all'].notna()&traits.completeness.reindex(Q.index).notna()]
    y=Q.loc[eligible,k+'_all']; st=strata.reindex(eligible)
    for fam in C.loc[C.variable==k,'family']:
        has=pd.Series(eligible.isin(carriers[fam]),index=eligible); dif={}
        for name,ids in st.groupby(st).groups.items():
            c=has.loc[ids]
            if c.any() and (~c).any(): dif[name]=y.loc[ids][c].mean()-y.loc[ids][~c].mean()
        if not dif: raise ValueError(f'No informative strata: {fam} {k}')
        per[(fam,k)]=pd.Series(dif)
        mid,lo,hi=summary(list(dif.values()))
        rows.append(dict(family=fam,variable=k,taxonomic_families=len(dif),median_difference=mid,ci_low=lo,ci_high=hi,unit='km' if k=='km' else 'log10 enrichment ratio'))
pd.DataFrame(rows).to_csv(out/'marker_effects.tsv',sep='\t',index=False,float_format='%.6g')
G=pd.read_csv(GFILE,sep='\t').fillna(''); C['annotation']=C.pfam.fillna('')+' | '+C.desc.fillna(''); rows=[]
for _,group in G.iterrows():
    if not group['pattern']: continue
    for k in ['RS','RD','DS','km']:
        for direction in ['+','-']:
            sub=C[(C.variable==k)&(C.direction==direction)&C.annotation.str.contains(group['pattern'])]
            if sub.empty: continue
            dif=pd.concat([per[(f,k)] for f in sub.family],axis=1).median(axis=1)
            mid,lo,hi=summary(dif.values)
            rows.append(dict(function=group['function'],variable=k,direction=direction,markers=len(sub),taxonomic_families=len(dif),median_difference=mid,ci_low=lo,ci_high=hi,unit='km' if k=='km' else 'log10 enrichment ratio'))
pd.DataFrame(rows).to_csv(out/'function_effects.tsv',sep='\t',index=False,float_format='%.6g')
