"""Audit signed support under repeated, fixed and distinct-site eligibility."""
from pathlib import Path
import pandas as pd,numpy as np
o=Path(__file__).parent
base=o.parents[1]/'sorting_draft/results'
a=pd.read_table(o/'transect_resampling_by_draw.tsv.gz')
assert len(a)==35700 and not a.duplicated(['seed','gate','family']).any()
counts=pd.read_table(o/'transect_resampling_draw_counts.tsv').set_index(['seed','gate'])
assert counts.stable_hits.sort_index().equals(a.groupby(['seed','gate']).hits.sum())
b=a.groupby(['family','gate']).hits.mean().unstack()
c=pd.read_table(o/'transect_resampling_compare.tsv',index_col=0)
pd.testing.assert_frame_equal(b,c[b.columns].sort_index(),check_names=False)
h=pd.read_table(o.parent/'convergence.tsv').query("variable=='km'").set_index('family')
assert (h.support_block10.sort_index()==b['repeat']).all()
print('Ten-site blocks',b.ge(.9).sum(),flush=True)
d=pd.read_table(o/'draws.tsv',dtype={'supported':str}).query('draw>0')
assert len(d)==800 and not d.duplicated(['draw','variable','definition']).any()
raw=pd.read_table(base/'habitat_marker_candidates.tsv.gz')
trip=raw[(raw.rp_q<.05)&(raw.rp_t*raw.screen_t>0)].copy()
assert len(trip)==986 and trip.family.nunique()==875
parts=[]
for k,t in raw.groupby('variable'):
 u=t[['family','variable','site_support']].copy()
 for rule in ['weighted','distinct']:
  source=d[(d.variable==k)&(d.definition==rule)]
  y=np.array([list(x) for x in source.supported],int)
  assert y.shape==(100,len(t))
  u[rule]=y.mean(axis=0)
 parts.append(u)
r=trip[['family','variable']].merge(pd.concat(parts),on=['family','variable'],validate='1:1')
r.to_csv(o/'site_support.tsv',sep='\t',index=False)
assert r.site_support.equals(r.weighted)
print('Largest difference',abs(r.site_support-r.weighted).max())
print(r[['site_support','weighted','distinct']].ge(.9).sum(),r.groupby('family')[['site_support','weighted','distinct']].max().ge(.9).sum())
print(r[r.family.str.startswith(('49Dr2__self_SemiBin_447_sub::49Dr2_360159_21','38Sr1__self_SemiBin_45::38Sr1_431454_16'))])
