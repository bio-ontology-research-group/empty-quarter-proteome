import gzip,runpy
import pandas as pd,numpy as np,scipy,sys
from scipy.sparse import load_npz
from pathlib import Path
print(sys.version,pd.__version__,np.__version__,scipy.__version__)
def fit(x,y,w):
 return np.linalg.solve((x.T*w)@x,(x.T*w)@y)[0]
def contrast(d,s,r):
 def avg(v):return np.log10(np.asarray(v)+1e-6).mean(0)
 return (avg(d)+avg(s))/2-avg(r)
assert np.allclose(contrast([[1,0,1]],[[1,0,0]],[[1,0,0]]),[0,0,3])
root=Path('../../../analysis')
inp=root/'sorting_draft/inputs'
def read(p,key):return pd.read_table(p,index_col=key,low_memory=False)
d=read('../P043/calls.tsv','id').query("label=='M108'").copy()
q=read('../P116/results.tsv','id').query('reverse==0')
assert set(q.index)==set(d[d.complete==1].index) and q.both.sum()==139
d['mag']=d.index.str.split('::').str[0]
selected=set(d.loc[(~d.mag.duplicated(False))&d.index.isin(q[q.both==1].index),'mag'])
m=open('../P043/ids').read().strip()
with gzip.open(inp/'og_by_species.tsv.gz','rt') as f:
 ids=next(l for l in f if l.startswith(m+'\t')).strip().split('\t')[2].split(',')
print('members genomes selected',len(d),len(set(ids)),len(selected))
assert set(ids)==set(d.mag) and len(d)==177
t=read(inp/'genome_traits.tsv','mag')[['size_bp','completeness','contamination']]
t['size']=np.log10(t.size_bp*100/t.completeness)
tax=read(inp/'taxonomy_r232.tsv','genome').iloc[:,-1].str.split(';',expand=True).iloc[:,:5]
tax=tax.replace(r'^.__$|^.__NA$',np.nan,regex=True)
t['order']=tax[3].fillna('missing')
t['family']=tax[4].fillna(tax.ffill(axis=1)[3]+'|'+t.order).fillna('none')
t['x']=t.index.isin(selected).astype(int)
ds,a,names,excluded=runpy.run_path(str(root/'revision/batch/refit.py'))['load']()
assert set(ids)<=set(names) and t.index.is_unique
z=t.loc[names].copy()
units=[];det={}
for u in pd.read_table('../P133/units.tsv').itertuples():
 groups=[ds.set_index('sample_id').index.get_indexer(h.split(',')) for h in (u.D,u.S,u.R)]
 ix=np.concatenate(groups)
 assert min(ix)>=0
 present=a[ix].max(0)>0
 det[u.site]=det.get(u.site,False)|present
 units.append((u,groups,present))
z['sites']=sum(det.values())
ok=(z.sites>=10)&~z.index.isin(excluded| (set(ids)-selected))&z.family.str.startswith('f__')&z.order.str.startswith('o__')&z.completeness.notna()
assert z[ok].groupby('family').order.nunique().max()==1
z[ok].to_csv('panel.tsv',sep='\t')
rows=[]
for j,(u,g,present) in enumerate(units):
 t=z[ok&present].assign(site=u.site,visit=u.visit,batch=u.batch,j=j)
 rows.append(t[t.groupby('family').x.transform('nunique')==2])
df=pd.concat(rows)
print('sites orders families carriers absent',df.site.nunique(),df.order.nunique(),df.family.nunique(),*[df[df.x==i].index.nunique() for i in [1,0]])
if df.site.nunique()<15 or df.order.nunique()<10 or df[df.x==1].index.nunique()<40:
 print("Planned stop before contrasts. Required 15 sites, 10 orders and 40 carriers.")
 sys.exit(0)
cols=['size','completeness','contamination','y']
df['y']=np.vstack([contrast(*(a[i] for i in g)) for u,g,present in units])[df.j,z.index.get_indexer(df.index)]
k=['site','visit','batch','order','family']
v=df.groupby(k+['x'])[cols].mean().unstack()
q=(v.xs(1,axis=1,level=1)-v.xs(0,axis=1,level=1)).reset_index()
q.to_csv('cells.tsv',sep='\t',index=False)
X=np.column_stack([np.ones(len(q)),q[cols[:-1]]])
y=q.y.to_numpy()
w=np.ones(len(q))
print('cells raw adjusted',len(q),y.mean(),fit(X,y,w))
rng=np.random.default_rng(196)
blocks=[]
for key in ['site','order']:
 idx,names=pd.factorize(q[key],sort=True)
 blocks.append((idx,len(names)))
 loo=[fit(X,y,(idx!=i).astype(float)) for i in range(len(names))]
 print(key,min(loo),max(loo))
def draw(i,n):return np.bincount(rng.integers(n,size=n),minlength=n)[i]
bs=[];bad=0
while len(bs)<2000:
 wt=draw(*blocks[0])*draw(*blocks[1])
 try:bs.append(fit(X,y,wt))
 except np.linalg.LinAlgError:
  bad+=1
  assert bad<=105
print('invalid',bad,'interval',np.quantile(bs,[.025,.975]))
np.savetxt('boot.tsv',bs)
