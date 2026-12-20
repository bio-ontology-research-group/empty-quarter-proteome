import pandas as pd,sys
print(sys.version,pd.__version__)
def flags(d,c):
 return [any(0<abs(i-j)<=5 for j in c) for i in d]
assert flags([5,16],[0,10])==[True,False]
b=pd.read_table('../P041/counts.tsv').query('c>0').set_index('genome')
m=pd.read_table('../P040/windows').focal_family.unique().item()
x=pd.read_csv('../P041/bins.gz',sep='\t',header=None,usecols=[0,1,2,3,4,6,7,13],quoting=3,keep_default_na=False)
x=x[x[0].isin(b.index)].sort_values([0,1,2])
assert not x.duplicated([0,1,2]).any()
z=x.groupby([0,1])
x['pos']=z.cumcount()
x['end']=z.cumcount(ascending=False)
u=x[x[13].str.contains(r'\bko:K(?:10674|06720)\b')].copy()
rows=[]
for (g,t),v in u.groupby([0,1]):
 c=v[v[13].str.split(',').map(lambda a:'ko:K06720' in a)]
 d=v[v[13].str.split(',').map(lambda a:'ko:K10674' in a)]
 for (_,r),hit,anyc in zip(d.iterrows(),flags(d.pos,c[c[7]==m].pos),flags(d.pos,c.pos)):
  rows.append([g,r[6],int(hit),int(not anyc and min(r.pos,r.end)>=5),int(r[13]=='ko:K10674' and r[4]-r[3]+1 in range(720,1081,3))])
a=pd.DataFrame(rows,columns='genome gene hit clear quality'.split()).join(b[['order','pass90']],on='genome')
assert a.gene.is_unique and a.groupby('genome').size().reindex(b.index,fill_value=0).eq(b.d).all()
assert a.groupby('genome').hit.max().reindex(b.index,fill_value=0).eq(b.local.gt(0)).all()
a.to_csv('genes.tsv',sep='\t',index=False)
def stats(y):
 h=y.groupby('genome').hit.max()
 return [len(y),len(y)-y.hit.sum(),len(h),len(h)-h.sum(),100*(h.mean()-y.hit.mean())]
for key,y in [('all',a),('pass',a[a.pass90==1]),('quality',a[a.quality==1])]:
 print(key,stats(y))
 print(pd.crosstab(y.groupby('genome').hit.transform('max')[y.hit==0],y.clear))
s=pd.DataFrame({o:stats(a[a.order!=o]) for o in sorted(set(a.order)-{'o__'})}).T
s.columns='genes missed bins absent difference'.split()
s.to_csv('omit.tsv',sep='\t')
print(len(s),s.difference.min(),s.difference.max())
