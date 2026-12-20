import pandas as pd,numpy as np
x=pd.read_table('all.tsv')
y=pd.read_table('independent/results.tsv').rename(columns={'k':'outside','id':'ref','adjusted':'adj'})
def matrix(a):return a.set_index(['outside','ref']).sort_index()[['sites','near','far','diff','adj']]
assert matrix(x).index.equals(matrix(y).index)
np.testing.assert_allclose(matrix(x),matrix(y),rtol=0,atol=1e-10)
print(len(x),x.g.nunique(),x.ref.nunique(),x.outside.nunique(),x.groupby('outside').ro.nunique().min())
print('overlap',len(set(x.g)&set(x.ref.str.split('::').str[0])))
print('per sample',x.g.str.split('__').str[0].nunique())
