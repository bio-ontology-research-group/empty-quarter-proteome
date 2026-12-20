from pathlib import Path
p=Path('tests/P133')
exec((p/'check/check.py').read_text().split("rng=np.random")[0])
p=Path("tests/P133")
panel=pd.read_table(p/'panel.tsv',index_col=0)
assert set(t.index)==set(panel.index)
assert np.allclose(Y.sum(1)/observed.sum(0),panel.loc[t.index,['DS','DR','SR']].values.T)
assert t.groupby(panel.order).order.nunique().max()==1
oi=pd.Index(panel.order.unique()).get_indexer(panel.loc[t.index].order)
assert min(oi)>=0
def estimate(si,orders):
 den=observed[si].sum(0)
 if not den.all():return
 y=Y[:,si,:].sum(1)/den
 j=np.repeat(np.arange(len(t)),np.bincount(orders,minlength=nord)[oi])
 x=A[j,0];c=A[j,1:]
 r=x-c@np.linalg.lstsq(c,x,rcond=None)[0]
 return (y[:,j]@r)/(r@x)
rng=np.random.default_rng(133)
results=[]
while len(results)<2000:
 v=estimate(rng.choice(nsite,nsite),rng.choice(nord,nord))
 if v is not None:results.append(v[[0,2,1]])
assert np.allclose(results,np.loadtxt(p/'boot.tsv'),atol=1e-10,rtol=0)
print('All draws verified',np.quantile(results,[.025,.975],axis=0))
