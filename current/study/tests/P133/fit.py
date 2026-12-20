import sys,gzip,runpy,platform
from pathlib import Path
import numpy as np,pandas as pd,scipy
print(platform.python_version(),np.__version__,pd.__version__,scipy.__version__)
def classify(c):
 if len(c)>1:return 'multi-mixed' if set(c)&set('VI') and set(c)-set('VI-?') else 'multi-other'
 if c in 'VI':return 'selected'
 return {'?':'partial','-':'unplaced'}.get(c,'other')
assert [classify(x) for x in ('V','I','-','?','VV','VA','L')]==['selected','selected','unplaced','partial','multi-other','multi-mixed','other']
root=Path('../../../analysis')
inp=root/'sorting_draft/inputs'
def read(p,key):return pd.read_table(p,index_col=key,low_memory=False)
d=pd.read_csv('../P046/ids',sep=' ',names=['genome','gene']).set_index('gene')
q=read('../P131/results.tsv','gene')
assert d.index.is_unique and len(d)==996 and q.index.is_unique and d.loc[q.index].genome.eq(q.genome).all()
d=d.join(q[['aa','length']]).fillna({'aa':'?'})
roster=d.groupby('genome').agg(aa=('aa',''.join),length=('length','first'))
roster['group']=roster.aa.map(classify)
print(roster.group.value_counts())
m='58Sr1__single_SemiBin_123::58Sr1_980504_63'
with gzip.open(inp/'og_by_species.tsv.gz','rt') as f:
 ids=next(l for l in f if l.startswith(m+'\t')).strip().split('\t')[2].split(',')
assert set(ids)==set(roster.index) and len(ids)==718 and sum(roster.group=='selected')==388
t=read(inp/'genome_traits.tsv','mag')[['size_bp','completeness','contamination']]
t['size']=np.log10(t.size_bp*100/t.completeness)
tax=read(inp/'taxonomy_r232.tsv','genome').iloc[:,-1].str.split(';',expand=True).iloc[:,:5]
tax=tax.replace(r'^.__$|^.__NA$',np.nan,regex=True)
t['order']=tax[3].fillna('missing')
t['family']=tax[4].fillna(tax.ffill(axis=1)[3]+'|'+t.order).fillna('none')
t=t.join(roster)
t['group']=t.group.fillna('absent')
t['x']=(t.group!='absent').astype(int)
r=runpy.run_path(str(root/'revision/batch/refit.py'))
ds,a,names,excluded=r['load']()
def triplet(arr):
 if any(len(x)==0 for x in arr):return
 d,s,b=[np.log10(x+1e-6).mean(0) for x in arr]
 y=np.stack([d-s,s-b,d-b])
 y[:,np.vstack(arr).max(0)==0]=np.nan
 return y
pilot=np.array([[[1,1,0]],[[0,1,0]],[[0,1,0]]])
v=triplet(pilot)
assert np.allclose(v[:,0],[6,0,6]) and not v[:,1].any() and np.isnan(v[:,2]).all() and triplet([*pilot[:2],[]]) is None
print('pilot passed')
avg=r['average_finite']
data={};units=[]
for (s,j,b),f in ds.query('batch_status=="complete"').groupby(['site','trip','batch']):
 arr=[f.index[f.compartment==k] for k in ['Deep','Surface','RootAdjacent']]
 y=triplet([a[i] for i in arr])
 if y is None:continue
 units.append([s,j,b,*[','.join(ds.loc[i,'sample_id']) for i in arr]])
 data.setdefault(s,{}).setdefault(j,[]).append(y)
pd.DataFrame(units,columns='site visit batch D S R'.split()).to_csv('units.tsv',sep='\t',index=False)
Y=np.stack([avg(np.stack([avg(np.stack(g)) for g in visits.values()])) for visits in data.values()])
det=np.isfinite(Y[:,0])
idx=t.reindex(names)
keep=(det.sum(0)>=10)&~idx.index.isin(excluded)&idx.group.isin(['selected','absent'])&idx.completeness.notna()
z=idx[keep].copy()
o=z[z.groupby('family').x.transform('nunique')>1]
print('sites, visits, triplets',len(data),sum(map(len,data.values())),len(units))
print('species, carriers, informative orders, families, carriers',len(z),z.x.sum(),o.order.nunique(),o.family.nunique(),o.x.sum())
assert len(data)>=20 and z.x.sum()>=100 and o.order.nunique()>=10
assert z.groupby('family').order.nunique().max()==1
Y=Y[:,:,keep];det=det[:,keep]
assert np.allclose(Y[:,0]+Y[:,1],Y[:,2],equal_nan=True)
Y=np.nan_to_num(Y).reshape(len(data),-1)
cols=['x','size','completeness','contamination']
X=(z[cols]-z[cols].groupby(z.family).transform('mean')).values
oi,orders=pd.factorize(z.order)
print(len(orders),'orders')
z[['DS','SR','DR']]=Y.mean(0).reshape(3,-1).T/det.mean(0)[:,None]
z.to_csv('panel.tsv',sep='\t')
def fit(sw,ow):
 den=sw@det
 if not den.all():return
 y=(sw@Y).reshape(3,-1)/den
 xt=X.T*ow[oi]
 try:return np.linalg.solve(xt@X,xt@y.T)[0]
 except np.linalg.LinAlgError:return
sw,ow=np.ones(len(data)),np.ones(len(orders))
print('DS SR DR',fit(sw,ow))
for key,w in [('sites',sw),('orders',ow)]:
 loo=[]
 for i in range(len(w)):
  w[i]=0;loo.append(fit(sw,ow));w[i]=1
 print(key,np.min(loo,0),np.max(loo,0))
 pd.DataFrame(loo,index=list(data) if key=='sites' else orders,columns=['DS','SR','DR']).to_csv(key+'.tsv',sep='\t')
rng=np.random.default_rng(133)
def draw(n):return np.bincount(rng.integers(n,size=n),minlength=n).astype(float)
bs=[];bad=0
while len(bs)<2000:
 v=fit(draw(len(sw)),draw(len(ow)))
 if v is None:
  bad+=1
  assert bad<=105
 else:bs.append(v)
print('invalid',bad,'intervals',np.quantile(bs,[.025,.975],axis=0))
np.savetxt('boot.tsv',bs,delimiter='\t')
