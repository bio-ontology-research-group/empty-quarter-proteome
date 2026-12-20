from pilot import score
import pandas as pd,numpy as np,sys
print(sys.version,pd.__version__,np.__version__)
root='../../../analysis/sorting_draft/inputs/'
t=pd.read_csv(root+'taxonomy_r232.tsv',sep='\t',index_col=0)
q=pd.read_csv(root+'mag_index.tsv',sep='\t',index_col=1)
F='V45PRr1__self_SemiBin_488::V45PRr1_161295_16'
b=pd.read_csv('window.gz',sep='\t',header=None,keep_default_na=False,usecols=[0,1,2,3,4,5,6,7,11,14],quoting=3)
b.columns='g c i start end strand gene family cog pf'.split()
idx={(x.g,x.c,x.i):(x.strand,x.pf) for x in b.itertuples()}
assert len(idx)==len(b)
d=b[b.pf.str.contains('Sulfate_transp')|b.family.eq(F)].copy()
assert set(zip(d.g,d.c,d.i))==set(pd.read_csv('anchors',sep=' ',header=None).itertuples(index=False,name=None))
d['f']=d.family.eq(F)
d['order']=d.g.map(t.canonical_gtdb_r232_classification.str.split(';').str[3])
d['hq']=d.g.map(q.quality_tier).eq('HQ')
d['length']=d.end-d.start+1
d[['full','hit','m2','m1','p2','next']]=pd.DataFrame([score(idx,(x.g,x.c,x.i),x.strand) for x in d.itertuples()],index=d.index)
d['anystrand']=d.next.map(lambda x:int(bool(x) and x[1]=='Usp'))
d['upper']=d.apply(lambda x:int(x.hit or (not x.f and x.next==(x.strand,'-'))),axis=1)
d['strict']=d.cog.eq('COG0659')&d.pf.eq('STAS,Sulfate_transp')
d.to_csv('copies.tsv',sep='\t',index=False)
print(d[d.f].groupby(['strict','full']).agg({'gene':'size','hit':'sum','anystrand':'sum'}))
print('missing order',d.order.isna().sum(),'no quality',(~d.g.isin(q.index)).sum())
a=d[d.full&d.order.notna()&d.order.ne('o__')&~d.family.isin(['','-'])]
s=a[a.strict]
def compare(x,name,col='hit'):
 v=x.groupby(['order','g','f'])[col].mean().unstack().dropna()
 z=v.groupby(level=0).mean()
 delta=z[True]-z[False]
 print(name,len(v),len(z),*z.mean(),delta.mean())
 if name=='primary':
  print(x[x.g.isin(v.index.get_level_values(1))].groupby('f').hit.agg(['size','sum']))
  z['delta']=delta
  z['n']=v.groupby(level=0).size()
  z.to_csv('orders.csv')
  v.to_csv('genomes.csv')
  print('nonzero',sum(delta>0),sum(delta<0),'LOO min',(delta.sum()-delta.max())/(len(delta)-1))
  print('interval',np.quantile(np.random.default_rng(58).choice(delta,(10000,len(delta))).mean(1),[.025,.975]))
 return delta.mean()
p=compare(s,'primary')
print('position contrast',p-np.mean([compare(s,k,k) for k in ['m2','m1','p2']]))
compare(s[s.hq],'HQ')
compare(s[(s.length/s.g.map(s[s.f].groupby('g').length.mean())).between(.8,1.2)],'length')
compare(s,'unknown','upper')
compare(a[a.pf.str.contains('Sulfate_transp')],'broad')
