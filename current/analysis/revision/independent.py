from pathlib import Path
import gzip,pandas as pd,numpy as np
from collections import Counter
from scipy.stats import fisher_exact
base=Path(__file__).resolve().parent
def read(n):return pd.read_csv(base/n,sep='\t')
a=read('annotations/reconciled_families.tsv.gz').set_index('og')
m=Counter();u=Counter()
with gzip.open(base/'inputs/family_annotation_long.tsv.gz','rt') as f:
 for row in f:
  family,match,cog,ko,n=row.strip().split('\t')
  if match in ('exact','same_stop') and family in a.index:
   m[family]+=int(n)
   if ko!='-' or cog not in ('S','-'):u[family]+=int(n)
for counts,key in [(m,'mapped_members'),(u,'release_informative')]:
 assert np.array_equal(a[key].values,[counts[q] for q in a.index])
ok=set(a.index[(a.dark==0)&a.ko.eq('-')&a.cog.isin(['S','-'])&a.mapped_members.gt(0)&a.release_informative.eq(0)])
assert ok==set(a.index[a.release_unassigned])
print('all crosswalk rows agree',len(a),len(ok))
c=read('../sorting_draft/results/neighbour_calls_by_family.tsv.gz')
t=read('../sorting_draft/results/shortlist/fitness_best_hits.tsv.gz')
b=read('annotations/blank_fitness_audit.tsv')
print('blanks',b.release_state.value_counts())
h=read('../sorting_draft/results/habitat_tests_by_family.tsv.gz').set_index('family')
p=read('../sorting_draft/results/rp_real.tsv.gz').set_index('og')
markers=set();stable=set()
for v in ['RS','RD','DS','km']:
 z=h[h['habitat_marker_'+v].astype(bool)&(p['q_'+v].reindex(h.index)<.05)&(p['t_'+v].reindex(h.index)*h['t_'+v]>0)]
 markers.update(z.index);stable.update(z.index[z['site_both_'+v]>=.9])
print('markers',len(markers),len(markers&ok),len(stable),len(stable&ok))
for cutoff,frac in [(1,.7),(2,.9)]:
 n=set(c.loc[(c.f>=cutoff)&(c.share>=frac),'og'])&ok
 x=t[t.q.isin(n)&(t.n_specific>0)].sort_values('bits',ascending=False).drop_duplicates(['orgId','locusId'])
 y=x.groups.map(lambda ss:{s.startswith(('carbon source','nitrogen source','nutrient','respiratory growth','anaerobic')) for s in ss.split(';')})
 tab=pd.crosstab(x.pcat.isin(list('CEFGHIPQ')),y.map(lambda s: next(iter(s)) if len(s)==1 else None))
 print('counts',len(n),len(n|(markers&ok)),tab.values,fisher_exact(tab.values))
g=read('convergence.tsv')
print(g[g.robust & g.all_campaigns & g.family.isin(ok)][['variable','desc','support_block10']])
