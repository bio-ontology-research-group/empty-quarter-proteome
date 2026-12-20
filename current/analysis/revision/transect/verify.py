from pathlib import Path
from scipy.stats import false_discovery_control
import pandas as pd,numpy as np
root=Path(__file__).parent
def read(n):return pd.read_table(root/'results'/n,index_col=0)
a=read('library_audit.tsv')
cols='extraction_kit library_kit instrument_id run_number flowcell'.split()
assert a.groupby(cols).size().max()==a.selected.sum()==97
assert a[a.selected].groupby(cols).ngroups==1 and a[a.selected].site.nunique()==37
r=read('robust.tsv.gz')
np.testing.assert_allclose(false_discovery_control(r.robust_p),r.robust_q,atol=1e-10)
v=read('screen.tsv.gz').join(read('tree.tsv.gz'),rsuffix='_tree').join(r[['robust_t','robust_q']])
v['ok']=(v.q_km<.05)&(v.q_km_tree<.05)&(v.robust_q<.05)&(v.t_km*v.t_km_tree>0)&(v.t_km*v.robust_t>0)
assert v.ok.sum()==115 and set(v[v.ok].index)==set(r[r.three_tests].index)
z=read('../../../sorting_draft/results/habitat_marker_candidates.tsv.gz').query("variable=='km' and rp_q<.05 and rp_t*screen_t>0")
b=read('../../convergence.tsv').query("variable=='km'")
assert set(b.index)==set(z[z.site_support>=.9].index)
x=b[b.robust&b.all_campaigns]
out=[]
for d in [z,b,x]:
 w=d.join(v[['t_km','t_km_tree','robust_t','ok']])
 tested=w.dropna(subset=['t_km','t_km_tree','robust_t'])
 same=(w.t_km*w.screen_t>0)&(w.t_km_tree*w.screen_t>0)&(w.robust_t*w.screen_t>0)
 out.append([len(w),len(tested),same.sum(),(w.ok&same).sum()])
print(out)
assert out==[[381,331,320,66],[119,116,116,51],[26,26,26,25]]
pd.DataFrame(out,columns=['families','testable','same','retained']).to_csv(root/'verified.tsv',sep='\t',index=False)
print(w.loc[~w.ok,['desc']]);print(r.loc['48PRr2__single_SemiBin_47_sub::48PRr2_947334_4'])
