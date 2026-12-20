import pandas as pd
x=pd.read_csv('../P041/bins.gz',sep='\t',header=None,usecols=[0,1,2,3,4,6,7,13],quoting=3,keep_default_na=False)
b=pd.read_table('../P143/bins.tsv').set_index('bin')
x=x[x[0].isin(b.index)].sort_values([0,1,3])
z=x.groupby([0,1])
x['left']=z.cumcount()
x['right']=z.cumcount(ascending=False)
c=x[x[13].str.contains(r'(^|,)ko:K06720(,|$)')]
d=x[x[13].str.contains(r'(^|,)ko:K10674(,|$)')]
q=d[d.groupby(0)[0].transform('size').eq(2)].merge(c[~c[0].duplicated(False)],on=0,suffixes=('d','c'))
print(len(q)//2)
v=q[(q['1d']!=q['1c'])|((q.leftd-q.leftc).abs()>5)]
v=v[(v.leftd>=5)&(v.rightd>=5)]
print(len(v))
n=d[4]-d[3]+1
good=d[(n%3==0)&n.between(720,1080)&(d[13]=='ko:K10674')&~d[7].isin(['-',''])]
v=v[v[0].isin(good.groupby(0).size().loc[lambda s:s==2].index)]
assert set(v[0])==set(pd.read_table('flow.tsv').query('stage=="eligible"').bin)
print(len(v),b.loc[v[0],'order'].nunique(),sum(v['1c']==v['1d']))
