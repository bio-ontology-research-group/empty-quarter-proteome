from analyse import *
s=catalogue()
m=pd.DataFrame([(f'b{i//2}',f's{i}',f'r{i}{c}',c,'2027-01-01','A','pass') for i in range(216) for c in ('deep','root')],columns='block site library compartment day batch reason'.split())
a=pd.DataFrame(0.,index=m.library,columns=s.index)
i,j,k=[s.query(q).index[0] for q in ['L==1 and not flag','C==1 and D==0 and not flag','C==0 and D==0']]
a[k]=100.
v=np.arange(216)/215
a.iloc[::2,a.columns.get_indexer([i,j,k])]=np.stack([1+v,3+v,96-2*v],1)
r=analyse(m,a)
assert r['decision']=='supported'
np.testing.assert_allclose(r['primary']['mean'],[1.5,5,1.5,.75,1])
from scipy.stats import sem
np.testing.assert_allclose(r['primary'].lower.D,1.5-t.ppf(.95,107)*sem(v.reshape(-1,2).mean(1)))
assert analyse(m,a*0)['decision']=='inconclusive'
a2=a.copy();a2[j]=0
assert analyse(m,a2)['decision']=='not established'
m.loc[0,'batch']='B';a.iloc[4]=0
assert analyse(m,a)['excluded']==['b0','b1']
m.loc[:75,'reason']='lost'
assert analyse(m,a.iloc[76:])['decision']=='inconclusive'
for invalid in [a.iloc[76:,1:],a.iloc[76:]*(-1),a.iloc[76:]*np.nan]:
 try:analyse(m,invalid)
 except ValueError:continue
 raise AssertionError
print('Synthetic checks passed')
