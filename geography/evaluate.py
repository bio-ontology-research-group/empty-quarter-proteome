import engine as e
import pandas as pd,numpy as np
from pathlib import Path
out=Path('ranking')
def read(r,k,side,m='base'):
 f=pd.read_table(e.out/f'{r}-{side}-{k}-{m}.tsv.gz',index_col=0)
 assert f.index.equals(e.ids)
 ok=(f[['q','tq','pq']]<.05).all(axis=1)&(f.t*f.tree>0)&(f.t*f.perm>0)
 assert np.array_equal(f.hit,np.where(ok,np.sign(f.t),0))
 assert np.array_equal(f.testable,f[['q','tq','pq']].notna().all(axis=1))
 return f
def slope(w,k,names):
 p=e.prefs(e.raw(w,k),k)
 col=k+'_all'
 ii=np.flatnonzero((p[col+'_n']>=10)&p[col].notna())
 t=e.T.iloc[ii]
 if len(t)<10:return np.full(len(names),np.nan)
 g=pd.factorize(t.stratum)[0]
 X=e.X[ii][:,e.ids.get_indexer(names)].toarray().astype(float)
 C=t[['completeness','contamination','size']].values
 def center(a):
  d=np.zeros((max(g)+1,a.shape[1]))
  np.add.at(d,g,a)
  return a-(d/np.bincount(g)[:,None])[g]
 A=center(X);B=center(C)
 ok=(X.sum(0)>=5)&((1-X).sum(0)>=5)
 groups=np.zeros((max(g)+1,len(names)))
 np.add.at(groups,g,A**2)
 ok &= (groups>1e-10).sum(0)>=3
 A-=B@np.linalg.lstsq(B,A,rcond=None)[0]
 ss=(A*A).sum(0)
 return np.divide(A.T@center(p.iloc[ii][[col]].values).ravel(),ss,out=np.full(len(names),np.nan),where=ok&(ss>1e-8))
def select(r,k):
 a=pd.read_table(out/f'{r}-{k}.tsv',index_col=0)
 f=read(r,k,'train')
 assert a.index.equals(f.index[f.hit!=0]) and a.hit.equals(f.hit.loc[a.index])
 for m in ['quality','exact']:
  assert (a[m]==(read(r,k,'train',m).hit.loc[a.index]==a.hit)).all()
 assert a.eligible.equals(a.iloc[:, -11:-1].all(axis=1))
 good=a.index[a.eligible]
 a['selected']=a.eligible
 for kind in ['site','block']:
  for unique in [True,False]:
   if unique and kind=='block' and k!='km':continue
   if len(good):
    s=support[(support.region==r)&(support.key==k)&(support.kind==kind)&(support.distinct==unique)]
    assert sorted(s.seed)==list(range(1,101))
    counts=np.array([list(x) for x in s.signs],int).sum(0)
    a.loc[good,kind+str(int(unique))]=counts
    a.loc[good,'selected'] &= counts>=90
 return a
if __name__=='__main__':
 e.inputs()
 support=pd.read_table(out/'support.tsv',dtype={'signs':str})
 calls={(r,k):select(r,k) for r in e.regions for k in e.keys}
 rows=[];details=[]
 for r,sites in e.regions.items():
  w=e.partition(r,'test')
  assert set(w.site)==set(sites) and set(w.site).isdisjoint(e.partition(r,'train').site)
  for k in e.keys:
   a=calls[r,k]
   b=read(r,k,'test').loc[a.index]
   a=a.join(b.add_prefix('test_'))
   a['region']=r;a['key']=k
   a['agree']=b.testable&(b.t*a.hit>0)
   a['repeat']=b.hit==a.hit
   a['signed']=slope(w,k,a.index)*a.hit
   assert (a.signed[b.testable]*a.hit[b.testable]*b.t[b.testable]>0).all()
   delete=[]
   for i,chunk in enumerate(np.array_split(sites,4)):
    name='omit'+str(i+1);delete.append(name)
    a[name]=slope(w[~w.site.isin(chunk)],k,a.index)*a.hit
   details.append(a)
   for label,d in [('all',a),('selected',a[a.selected])]:
    c=d[d.test_testable]
    stable=c[delete].dropna()
    rows.append([r,k,label,len(d),len(c),c.agree.sum(),c.repeat.sum(),len(stable),(stable>0).all(axis=1).sum(),c.signed.median(),*c[delete].median().values])
 pd.concat(details).to_csv('predictions.tsv',sep='\t',index_label='family')
 z=pd.DataFrame(rows,columns='region key rule discoveries testable agree recur complete positive median omit1 omit2 omit3 omit4'.split())
 z.to_csv('results.tsv',sep='\t',index=False)
 print(z.iloc[:,:9].to_string(index=False))
