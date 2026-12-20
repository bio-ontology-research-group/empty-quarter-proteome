import runpy,numpy as np,pandas as pd
p='tests/P136/'
r=runpy.run_path(p+'check/check.py')
a=r['a']
q=pd.read_table(p+'cells.tsv')
def compare(q):
 k=['site','order','family','y','control','size','completeness','contamination']
 def sort(d):return d[k].sort_values(k).reset_index(drop=True)
 pd.testing.assert_frame_equal(sort(q),sort(a.rename(columns={'fam':'family','pos':'y','dr':'control'})),check_dtype=False,atol=1e-10,rtol=0)
compare(q)
bad=q.copy();bad.loc[0,'y']+=1
try:compare(bad)
except AssertionError:print('planted change rejected')
else:raise ValueError
assert a.triplet.nunique()==28 and len(a)==549
assert np.allclose(r['draws'],np.loadtxt(p+'boot.tsv'),atol=1e-12,rtol=0)
x=q[['size','completeness','contamination']].values
y=q.y.values
b=y.mean()-x.mean(0)@np.linalg.lstsq(x-x.mean(0),y-y.mean(),rcond=None)[0]
assert abs(b-r['fit'](r['w']))<1e-12
print('cells and draws agree',b)
for col in ['y','control']:
 y=q[col].values
 print(col,y.mean()-x.mean(0)@np.linalg.lstsq(x-x.mean(0),y-y.mean(),rcond=None)[0])
