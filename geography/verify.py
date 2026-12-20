"""Recount decisions using the compact evidence without the full survey archive."""
from pathlib import Path
import numpy as np,pandas as pd
def table(path):return pd.read_table(path)
sites=table('folds.tsv')
assert sites.site.is_unique and sites.km.is_monotonic_increasing
assert sites.region.tolist()==['west']*20+['middle']*20+['east']*19
c=table('../current/analysis/revision/flags/campaign.tsv')
assert len(c)==946 and c.hit_odd.all() and not c.duplicated(['family','variable']).any()
for is_km,expected in [(False,[685,444,8]),(True,[261,223,36])]:
 d=c[c.variable.eq('km')==is_km]
 hit=(d[['sq_even','tq_even','rq_even']]<.05).all(axis=1)
 for col in ['screen_even','tree_even','robust_even']:
  hit &= d[col]*d.screen_odd>0
 assert hit.equals(d.replicated)
 assert [len(d),d.testable_even.sum(),hit.sum()]==expected
 print('transect' if is_km else 'compartments',expected)
p=table('predictions.tsv')
s=table('results.tsv')
support=pd.read_table('ranking/support.tsv',dtype={'signs':str})
assert len(s)==24 and not s.duplicated(['region','key','rule']).any()
assert not p.duplicated(['region','key','family']).any()
assert len(p)==s[s.rule=='all'].discoveries.sum()
for (r,k),a in p.groupby(['region','key']):
 for prefix in ['','test_']:
  valid=a[[prefix+v for v in ['q','tq','pq']]].notna().all(axis=1)
  assert (valid==a[prefix+'testable']).all()
  t=a[prefix+'t']
  keep=(a[[prefix+v for v in ['q','tq','pq']]]<.05).all(axis=1)
  for col in ['perm','tree']:keep &= a[prefix+col]*t>0
  assert (np.where(keep,np.sign(t),0)==a[prefix+'hit']).all()
 assert a.hit.abs().eq(1).all()
 selected=a['quality exact refined kit known trip1 trip2 trip3 trip4 trip5'.split()].all(axis=1)
 assert selected.equals(a.eligible)
 sub=support[(support.region==r)&(support.key==k)]
 expected={'site0','site1','block0'}|({'block1'} if k=='km' else set())
 if selected.any():
  for (kind,distinct),group in sub.groupby(['kind','distinct']):
   field=kind+str(int(distinct))
   expected.remove(field)
   assert sorted(group.seed)==list(range(1,101))
   counts=np.asarray([list(row) for row in group.signs],int).sum(axis=0)
   assert np.array_equal(a[field][a.eligible],counts)
   selected &= a[field]>=90
  assert not expected
 else:assert sub.empty
 assert selected.equals(a.selected)
 for rule,z in [('all',a),('selected',a[selected])]:
  b=z[z.test_testable]
  beta=b['signed omit1 omit2 omit3 omit4'.split()]
  complete=beta.iloc[:,1:].dropna()
  nums=[len(z),len(b),(b.signed>0).sum(),(b.hit==b.test_hit).sum(),len(complete),(complete>0).all(axis=1).sum()]
  row=s[(s.region==r)&(s.key==k)&(s.rule==rule)].iloc[0]
  np.testing.assert_allclose(row.iloc[3:].to_numpy(float),nums+beta.median().tolist(),atol=1e-10,equal_nan=True)
print('Verified all campaign, regional and selection counts and signed medians')
cov=table('coverage.tsv')
assert len(cov)==24 and not cov.duplicated(['region','side','key']).any()
for row in cov.itertuples():
 a=p[(p.region==row.region)&(p.key==row.key)]
 if row.side=='train':
  assert row.hits==len(a) and (a.species==row.species).all()
 else:
  assert (a.test_species==row.species).all()
  assert row.testable>=a.test_testable.sum() and row.hits>=a.repeat.sum()
markers=table('../current/study/source-data/campaign.tsv')[['marker','family']]
d=p[p.key=='RD'].merge(markers)
assert len(d)==6
assert (d.hit==-1).all()
assert (d.selected==(d.region=='east')).all()
assert (d.exact==(d.region=='east')).all()
assert (d.test_testable==(d.region!='east')).all()
for marker,target in [('D',[.80,1.12]),('C',[.36,.44])]:
 a=d[(d.marker==marker)&(d.region!='east')].set_index('region').loc[['west','middle']]
 assert a.repeat.all()
 np.testing.assert_allclose(a.signed,target,atol=.005)
 omits=a['omit1 omit2 omit3 omit4'.split()]
 assert (omits>0).sum().sum()==omits.count().sum()==(7 if marker=='D' else 8)
print('Verified coverage and paired-family results')
