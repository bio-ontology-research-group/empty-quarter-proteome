"""Recalculate q values and intersection membership from the fitted raw tables."""
import pandas as pd,numpy as np,sys
from scipy.stats import false_discovery_control
from pathlib import Path
out=Path(__file__).resolve().parent
def read(p):return pd.read_csv(p,sep='\t',index_col=0)
def verify(w,keys,batch=False):
 results=[]
 scr=read(w/('screen.tsv.gz' if batch else 'main.tsv.gz'));tree=read(w/'tree.tsv.gz')
 sets=[];seen=set();retained=set();joint=[]
 if batch:
  org=read(out.parent/'sorting_draft/results/habitat_marker_candidates.tsv.gz')
  org=org[(org.rp_q<.05)&(org.rp_t*org.screen_t>0)]
  sample=read(out/'convergence.tsv')
 for k in keys:
  perm=read(w/(f'robust_full_{k}.tsv.gz' if batch else f'permutation_{k}.tsv.gz'))
  assert perm.index.is_unique and scr.index.is_unique and tree.index.is_unique
  good=perm.p.dropna()
  np.testing.assert_allclose(false_discovery_control(good),perm.loc[good.index,'q'],rtol=1e-6,atol=2e-10)
  a=scr['t_'+k];z=tree['t_'+k]
  hit=(scr['q_'+k]<.05)&(tree['q_'+k]<.05)&(a*z>0)
  three=hit&(a*perm.t>0)&(perm.q<.05)
  calls=set(three[three].index);sets.append(calls)
  row=[w.name,k,len(good),hit.sum(),len(calls)]
  if batch:
   assert calls==set(perm.index[perm.three_tests])
   y=org[org.variable==k];same=set(y.index[(a.reindex(y.index)*y.screen_t>0)])&calls
   seen.update(y.index);retained.update(same)
   joint.extend(same & set(sample.index[(sample.variable==k)&sample.robust&sample.all_campaigns]))
   row.extend([len(same),len(same&set(sample.index[sample.variable==k]))])
   for name in sample[(sample.variable==k)&sample.desc.str.contains('YCII|Chromate',na=False)].index:
    print(name,k,perm.loc[name,'q'],name in same)
  else:
   v=pd.read_csv(w/f'counts_{k}.tsv',sep='\t').iloc[0]
   assert v.three_test==len(calls) and v.two_test==hit.sum()
   markers=pd.read_table(w/'markers.tsv'); sub=set(markers.loc[(markers.bh=='matched')&(markers['var']==k),'og']); matched=len(sub&set(perm.index[(perm.q<.05)&(perm.t*a.reindex(perm.index)>0)])); assert matched==v.three_test_matched; row.append(matched)
  results.append(row)
 if batch:
  counts=[len(set.union(*sets)),len(seen),len(retained),len(joint),len(set(joint))]
  print('Union and joint',counts)
  pd.testing.assert_frame_equal(pd.DataFrame([counts],columns='batchUnion batchOriginal batchSame batchJointRows batchJoint'.split()),pd.read_table(out/'batch/union.tsv'),check_dtype=False)
 return results
if __name__=='__main__':
 a=verify(out/'batch/results',['RS','RD','DS'],True)
 print(a)
 pd.testing.assert_frame_equal(pd.DataFrame(a,columns='run contrast tested both triple retained stable_retained'.split()),pd.read_table(out/'batch/verified.tsv'),check_dtype=False)
 if len(sys.argv)>1:
  w=Path(sys.argv[1]);all_rows=[]
  for j in range(1,11):
   d=w/f's{j:02d}'
   if len(list(d.glob('counts_*.tsv')))<4:continue
   all_rows.extend(verify(d,['RS','RD','DS','km']))
  tab=pd.DataFrame(all_rows,columns='run contrast tested both triple matched'.split())
  print(tab.groupby('run').triple.sum(),tab.groupby('contrast').triple.agg(['median','min','max']))
  assert len(tab)==40
  pd.testing.assert_frame_equal(tab,pd.read_table(out/'null/verified.tsv'),check_dtype=False)
