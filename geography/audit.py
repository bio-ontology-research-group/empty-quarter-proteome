import engine as e,numpy as np,pandas as pd
e.inputs()
assert e.T.completeness.notna().all()
s=pd.read_table('folds.tsv',index_col=0)
assert e.km.index.equals(s.index)
for r in e.regions:
 w=e.partition(r,'train')
 v=e.partition(r,'test')
 assert sorted(w.index.tolist()+v.index.tolist())==list(range(546))
 assert set(w.site).isdisjoint(v.site)
 assert set(v.site)==set(s.index[s.region==r])
 for k in e.keys:
  for mode in ['base','exact','kit','known','refined','trip1','trip2','trip3','trip4','trip5']:
   data=e.raw(w,k,mode)
   assert set(data[0]).issubset(set(w.site)) and len(data[0])==len(set(data[0]))
  p=e.prefs(e.raw(w,k),k)
  idx,t,lam=e.st.fit(e.X,e.st.models(p,k))
  train=pd.read_table(f'fits/{r}-train-{k}-base.tsv.gz',index_col=0)
  assert sorted(e.ids[idx])==sorted(train.index[train.both!=0])
  np.testing.assert_allclose(train.t.iloc[idx],t[idx])
  print(r,k,len(w),len(v),len(idx),flush=True)
