"""Recount raw full-table intersections independently of the reporting joins."""
import pandas as pd,numpy as np
from pathlib import Path
d=Path(__file__).resolve().parent
rank=pd.read_table(d.parent/'rank/ranked.tsv')
def read(p):return pd.read_table(p,index_col=0)
calls={}
for mode in ('odd','even','remove','score'):
 x=read(d/mode/'screen.tsv.gz'); y=read(d/mode/'tree.tsv.gz')
 sets=set()
 for k in ('RS','RD','DS','km'):
  keep=(x['q_'+k]<.05)&(y['q_'+k]<.05)&(x['t_'+k]*y['t_'+k]>0)
  if mode!='score':
   r=read((d if mode=='remove' else d/mode)/f'robust_{k}.tsv.gz').reindex(x.index)
   keep&=(r.q<.05)&(r.t*x['t_'+k]>0)
  sets.update((i,k,'+' if t>0 else '-') for i,t in x.loc[keep,'t_'+k].items())
 calls[mode]=sets
 df=pd.read_table(d/mode/'comparison.tsv')
 assert set(df[df.retained][['family','variable','direction']].itertuples(index=False,name=None))==sets&set(rank[['family','variable','direction']].itertuples(index=False,name=None))
 print(mode,len(sets),df.retained.sum(),df.query('priority').retained.sum())
a=pd.read_table(d/'campaign.tsv')
assert len(a)==len(calls['odd'])
assert {(r.family,r.variable,'+' if r.screen_odd>0 else '-') for r in a.itertuples() if r.replicated}==calls['odd']&calls['even']
print('same direction and contrast',len(calls['odd']&calls['even']))
