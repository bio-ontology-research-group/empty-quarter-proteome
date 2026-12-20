"""Recount decisions from individual test rows and resampling outcomes."""
import pandas as pd,numpy as np
from pathlib import Path
R=Path('revision')
def read(path,**kw):return pd.read_table(path,float_precision='round_trip',**kw)
h=read(R/'habitat_tests_by_family.tsv.gz',index_col=0)
assert h.index.is_unique and h.t_km.notna().sum()==86554
candidate=read('sorting_draft/results/habitat_marker_candidates.tsv.gz')
dr=read(R/'resampling/draws.tsv',dtype={'supported':str})
orig=read(R/'convergence.tsv')
blocks=read(R/'resampling/transect_resampling_by_draw.tsv.gz').query("gate=='unique'").groupby('family').hits.mean()
alljoint=set();allpriority=set();batches=set()
for k in ['RS','RD','DS','km']:
 batch=read(R/('transect/results/robust.tsv.gz' if k=='km' else f'batch/results/robust_full_{k}.tsv.gz'),index_col=0)
 bp='robust_' if k=='km' else ''
 t=h['t_'+k]
 same=(h['t_'+k+'_tree']*t>0)&(h['q_'+k+'_tree']<.05)&(h['q_'+k]<.05)
 passed=same&(h['t_permutation_'+k]*t>0)&(h['q_permutation_'+k]<.05)
 assert (same==h['two_test_candidate_'+k]).all() and (passed==h['habitat_marker_'+k]).all()
 surviving=set(h[passed].index)
 for col in ['screen_','tree_',bp]:
  valid=(batch[col+'q']<.05)&(batch[col+'t']*t.reindex(batch.index)>0)
  surviving&=set(batch[valid].index)
 assert surviving==set(h.index[h['batch_retained_'+k]])
 batches.update(surviving)
 b=dr.query("definition=='distinct' and draw>0 and variable==@k")
 counts=pd.Series(np.array([list(x) for x in b.supported],int).mean(0),index=candidate[candidate.variable==k].family)
 np.testing.assert_array_equal(counts.reindex(t[passed].index),h.loc[passed,'distinct_'+k])
 direct=orig[orig.variable==k]
 direct=direct[(direct.support_block10>=.9)&(direct.site_support>=.9)&direct.known_batch&direct.within_batch&direct.pass90_three&direct.refined&direct.filter(regex='^leave_campaign_').all(axis=1)]
 assert set(direct.family)==set(h.index[h['joint_'+k]])
 alljoint.update(direct.family)
 final=set(counts[counts>=.90].index)&surviving&set(direct.family)
 if k=='km':final&=set(blocks[blocks>=.90].index)
 assert final==set(h.index[h['priority_'+k]])
 print(k,same.sum(),passed.sum(),len(surviving),len(direct),len(final))
 allpriority.update(final)
assert len(alljoint)==39 and len(allpriority)==30 and len(batches)==213
t=read(R/'thinning/transect_thinning/original_families.tsv.gz')
mask=t.screen_q.lt(.05)&t.tree_q.lt(.05)&(t.screen_t*t.tree_t>0)&(t.screen_t*t.family.map(h.t_km)>0)
assert mask.eq(t.retained).all()
f=t.assign(hit=mask).groupby(['mode','seed']).hit.sum()
assert f.eq(read(R/'thinning/transect_thinning/counts.tsv').set_index(['mode','seed']).original_retained).all()
print('Matched library and metadata fits',len(f),len(t))
scope=read(R/'prioritisation.tsv').query('priority').drop_duplicates('family')
assert set(scope.family)==allpriority
print('Priority release unassigned',scope.release_unassigned.sum(),'generic only',sum(scope.release_unassigned&scope.member_named_genes.eq(0)))
t=read('sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz',usecols=['genome','contig','index','offset','strand','family','gene','pfam'])
u=t[t.offset.eq(0)]
du=u[u.family.str.endswith('::49Dr2_360159_21')]
cy=u[u.family.str.endswith('::49Dr2_360159_20')]
join=du.assign(index=du['index']-du.strand.map({'+':1,'-':-1})).merge(cy,on=['genome','contig','index','strand'])
assert [len(du),len(cy),len(join),join.pfam_y.str.contains('Cytochrome_CBB3').sum()]==[285,64,32,31]
print('Direct centre-to-centre joins',len(join),join.genome.nunique())
print('All checks passed')
