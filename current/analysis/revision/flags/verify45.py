"""Recompute all intersections and contrast retention from the paired library refits."""
import pandas as pd,numpy as np
from pathlib import Path
d=Path(__file__).resolve().parent
rank=pd.read_table(d.parent/'rank/ranked.tsv')
s=d.parents[1]/'sorting_draft/inputs'
def read(p):return pd.read_table(p,index_col=0)
a=read(d/'control546/q4_species_pref.tsv');b=read(d/'without45/q4_species_pref.tsv')
assert np.allclose(a[['DS_all','DS_all_n']],b[['DS_all','DS_all_n']],equal_nan=True)
old=read(s/'q4_species_pref.tsv').reindex(a.index)
for v in ['RS','RD','DS','km']:
 print(v,'changes',np.sum(~np.isclose(a[v+'_all'],b[v+'_all'],equal_nan=True)),'max deviation old',np.nanmax(abs(a[v+'_all']-old[v+'_all'])))
def calls(mode):
 z=d/mode
 x=read(z/'screen.tsv.gz'); y=read(z/'tree.tsv.gz')
 sets=set()
 for k in ['RS','RD','DS','km']:
  t=read(z/f'robust_{k}.tsv.gz').reindex(x.index)
  ok=(x['q_'+k]<.05)&(y['q_'+k]<.05)&(t.q<.05)&(x['t_'+k]*y['t_'+k]>0)&(x['t_'+k]*t.t>0)
  sets.update((i,k,'+' if v>0 else '-') for i,v in x.loc[ok,'t_'+k].items())
 audit=pd.read_table(z/'audit.tsv')
 keys=['family','variable','direction']
 assert sets&set(rank[keys].itertuples(index=False,name=None))==set(audit[audit.retained][['family','variable','sign']].itertuples(index=False,name=None))
 print(mode,len(sets),len(set(k[0] for k in sets)),audit.retained.sum(),audit[audit.priority].retained.sum())
 print(audit[audit.priority & ~audit.retained].to_string(index=False))
 return sets
x=calls('control546');y=calls('without45')
print('same direction and contrast',len(x&y))
