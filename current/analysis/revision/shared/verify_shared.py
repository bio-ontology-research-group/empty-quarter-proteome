"""Recalculate corrections, check membership against truth and summarise signed recovery."""
from pathlib import Path
import numpy as np,pandas as pd,sys,concurrent.futures
from scipy.stats import false_discovery_control
def read(p):return pd.read_table(p,float_precision='round_trip')
def verify(d):
 a=read(d/'calls.tsv');truth=read(d/'truth.tsv')
 assert (a.genomes==5437).all() and (a.nperm==1000).all() and len(a)==32
 assert (a.true+a.false==a.calls).all() and not a.duplicated(['contrast','rule']).any()
 for k,r in a.groupby('contrast'):
  t=truth[truth.contrast==k].set_index('family').effect
  assert t.index.is_unique and len(t)==r.nplant.iat[0]
  q=read(d/f'permutation_{k}.tsv.gz').set_index('og')
  assert q.index.is_unique and q.draws.between(1,1000).all()
  p=q.p.dropna()
  np.testing.assert_allclose(false_discovery_control(p),q.loc[p.index,'q'],rtol=1e-8,atol=1e-13)
  s=read(d/f'intersection_{k}.tsv').set_index('og')
  assert s.index.is_unique and q.loc[s.index,'q'].lt(.05).all()
  if (d/f'first_test_calls_{k}.tsv.gz').exists():
   b=read(d/f'first_test_calls_{k}.tsv.gz').set_index('og')
   x=q.reindex(b.index)
   y=read(d/f'matched_pairs_{k}.tsv').set_index('og').sign
   two=b.screen&b.tree&(b.t_tree*b.t_screen>0)
   both=b.screen&(x.q<.05)&(x.t*b.t_screen>0)
   assert set(b.index[two&both])==set(s.index)
   for label,z in [('screen',b.t_screen[b.screen]),('tree',b.t_tree[b.tree]),('screen_tree',b.t_screen[two]),('screen_permutation',b.t_screen[both]),('matched_pairs',y)]:
    u=r[r.rule==label].iloc[0]
    assert len(z)==u.calls and z.index.is_unique and z.index.isin(t.index).sum()==u.true
    assert (z*t.reindex(z.index)<0).sum()==u.wrong_sign
  for rule,ids in [('three',s.index),('conditional',s.index[s.retained==True])]:
   hits=ids.intersection(t.index)
   x=r[r.rule==rule].iloc[0]
   assert len(ids)==x.calls and len(hits)==x.true
   assert (t.loc[hits]*q.loc[hits,'t']<0).sum()==x.wrong_sign
 return a
if __name__=='__main__':
 root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'results'
 paths=sorted(x.parent for x in root.glob('n*/calls.tsv'))
 with concurrent.futures.ProcessPoolExecutor(5) as pool:
  allrows=pd.concat(pool.map(verify,paths))
 print(len(paths),'runs')
 assert len(paths)==240 and len(allrows)==7680
 g=allrows.groupby(['nplant','share','replicate','rule'])
 a=g[['calls','true','wrong_sign','false','false_carrier_overlap']].sum().reset_index()
 a['signed']=a.true-a.wrong_sign
 a['precision']=a.signed/a.calls
 a['recall']=a.signed/(4*a.nplant)
 a['fraction_related']=a.false_carrier_overlap/a.false
 a.to_csv(root/'verified_runs.tsv',sep='\t',index=False)
 out=a.groupby(['nplant','share','rule']).agg(n=('calls','size'),any_call=('calls',lambda t:(t>0).sum()),maximum=('calls','max'),calls=('calls','median'),hits=('signed','median'),precision=('precision','median'),recovery=('recall','median'),overlap=('fraction_related','median')).reset_index()
 assert np.where(out.nplant==0,out.n==30,out.n==10).all()
 print(out.query("rule=='three'").round(3).to_string(index=False))
 out.to_csv(root/'verified.tsv',sep='\t',index=False)
