"""Rebuild release flags, keeping the original screen and resampling definitions explicit."""
import pandas as pd
from pathlib import Path
def flags(a,rp):
 d=Path(__file__).resolve().parents[1]
 b=pd.read_table(d/'profiles/results/joint_associations.tsv')
 s=pd.read_table(d/'resampling/site_support.tsv')
 h=pd.read_table(d/'resampling/transect_resampling_compare.tsv').set_index('family')
 keys=['RS','RD','DS','km']
 a=a.drop(columns=a.filter(regex='^habitat_marker_').columns)
 for k in keys:
  pair=(a['q_'+k]<.05)&(a['q_'+k+'_tree']<.05)&(a['t_'+k]*a['t_'+k+'_tree']>0)
  a['two_test_candidate_'+k]=pair
  a['habitat_marker_'+k]=pair&(rp['q_'+k]<.05)&(rp['t_'+k]*a['t_'+k]>0)
  a['q_permutation_'+k]=rp['q_'+k]
  a['t_permutation_'+k]=rp['t_'+k]
  r=b[b.variable.eq(k)].set_index('family')
  a['joint_'+k]=a.index.isin(r.index[r.joint_gate.eq(1)])
  if k=='km':
   v=pd.read_table(d/'transect/results/original_families_comparison.tsv').query('same_direction_and_three_tests==1')
  else:
   v=pd.read_table(d/'batch/results/matched_and_original_candidates.tsv').query('contrast==@k and matched_three_tests and original_three_tests and retained_original_direction')
  a['batch_retained_'+k]=a.index.isin(v.family)
  assert (a['joint_'+k]&a['batch_retained_'+k]).sum()==(r.joint_gate.eq(1)&r.batch_all_three_same_direction.eq(1)).sum()
  a['distinct_'+k]=s[s.variable.eq(k)].set_index('family').distinct
  a['priority_'+k]=a['joint_'+k]&a['batch_retained_'+k]&(a['distinct_'+k]>=.90)
  if k=='km':
   a['distinct_block10_km']=h.unique
   a['priority_km'] &= a.distinct_block10_km.ge(.90)
 for prefix in ['two_test_candidate','habitat_marker','joint','batch_retained','priority']:
  a[prefix+'_any']=a[[prefix+'_'+k for k in keys]].any(axis=1)
  print(prefix,a[[prefix+'_'+k for k in keys+['any']]].sum().tolist(),flush=True)
 assert a.habitat_marker_any.sum()==875 and a.two_test_candidate_any.sum()==1313
 return a
