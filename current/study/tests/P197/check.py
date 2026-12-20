import pandas as p
print(p.__version__)
root='../../../analysis/sorting_draft/inputs/'
tax=p.read_table(root+'taxonomy_r232.tsv',index_col=0).iloc[:,-1].str.split(';',expand=True)[[3,4]]
tax=tax[~tax.isin(['o__','f__','o__NA','f__NA']).any(axis=1)]
g=p.read_csv('genes',sep=' ',names=['id','complete'])
assert len(g)==177 and g.complete.sum()==169
g['a']=g.id.str.split('::').str[0]
l=p.read_table('local',header=None,index_col=1)[0].to_dict()
r=g[g.complete.eq(1)&~g.a.duplicated(False)].copy()
def shift(k,d):
 c,i=k.rsplit('_',1)
 return l.get(c+'_'+str(int(i)+d))
r['x']=r.id.map(lambda k:shift(k,-1))
r['y']=r.id.map(lambda k:shift(k,1))
r=r.join(tax,on='a',how='inner')
h=p.read_table('hits',names=['x','i'])
h['b']=h.i.str.split('::').str[0]
h=h.join(tax,on='b',how='inner')
u=r.dropna().query('x!=y')
v=u.merge(h,on=['x',3,4]).merge(h.rename(columns={'x':'y','i':'j'})[['y','b','j']],on=['y','b'])
v=v[v.a!=v.b]
def pos(z):return z.str.rsplit('_',n=1,expand=True)
a,b=pos(v.i),pos(v.j)
v['d']=(a[1].astype(int)-b[1].astype(int)).abs().where(a[0]==b[0])
v['carrier']=v.b.isin(g.a).astype(int)
v=v[(v.carrier==0)|v.b.isin(r.a)]
for name,ids in [('primary',p.read_table('../P105/model.tsv').mag),('diagnostic',tax.index.difference(open(root+'excluded_genomes.txt').read().split()))]:
 print(name,len(tax.index.intersection(ids)),r.a.isin(ids).sum(),u.a.isin(ids).sum())
 w=v[v.a.isin(ids)&v.b.isin(ids)]
 if name=='primary':
  q=p.read_table('matches.tsv')
  def rows(df):return sorted(df.fillna(-1).itertuples(index=False,name=None))
  assert rows(q)==rows(w[['a',3,4,'carrier','b','i','j','d']])
 for c,z in w.groupby('carrier'):
  for y in [z,z.dropna(subset=['d']),z[z.d==1],z[z.d==2]]:
   print(c,y[['a','b',4,3]].nunique().tolist())
  if c:
   z=z[z.d==2]
   mid=z.i.str.rsplit('_',n=1).str[0]+'_'+((pos(z.i)[1].astype(int)+pos(z.j)[1].astype(int))//2).astype(str)
   print('actual recovery',z[mid.isin(r.id)].a.nunique(),z[mid.isin(r.id)].b.nunique())
