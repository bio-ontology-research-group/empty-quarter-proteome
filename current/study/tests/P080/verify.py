import pandas as pd,numpy as np
t=pd.read_table('../P053/targets')
b=pd.read_table('../P052/bins.gz',header=None,usecols=[0,1,2,3,4,5,6,7,11,14])
s=b[(b[11]=='COG4941')&b[0].isin(t.g)].copy()
s['up']=s[2]-s[5].map({'+':1,'-':-1})
x=s.merge(b,left_on=[0,1,'up'],right_on=[0,1,2],suffixes=('_s','_y'),how='left')
z=x[(x['11_y']=='COG3795')&(x['5_y']==x['5_s'])].copy()
assert set(z['6_s'])==set(t.gene_n)
z['f']=z['7_y'].eq('30PRr3__self_SemiBin_152_sub::30PRr3_1046076_3')
z['gap']=np.where(z['5_y']=='+',z['3_s']-z['4_y'],z['3_y']-z['4_s'])-1
z['order']=z[0].map(t.groupby('g').order.first())
g=z.groupby(0).gap
z['pair']=(g.rank(ascending=False)-1)/(g.transform('size')-1)
z['win']=np.where(g.rank(method='min')==1,1/g.rank(method='max'),0)
a=z[z.f].set_index(0)
r=pd.read_csv('results.csv').query("subset=='all'").set_index('genome').loc[a.index]
assert np.allclose(a[['pair','win']],r[['rank','first']])
print(a.groupby('order')[['pair','win']].mean().mean())
print(len(s),len(z),s[~s[6].isin(t.gene_n)][0].nunique())
