from pathlib import Path
import pandas as pd,numpy as np,sys,scipy
out=Path('tests/P284')
root=Path('../analysis/revision/batch')
sys.path.insert(0,str(root))
import refit as b
print(sys.version,pd.__version__,np.__version__,scipy.__version__)
def weights(h,o):
 p=h.fillna(0)
 q=h.fillna(1)
 return pd.DataFrame(dict(total=1,paired=p,other=1-q,missing=q-p,expected=p.groupby(o).transform('mean'),excess=p-p.groupby(o).transform('mean'),inclusive=q-q.groupby(o).transform('mean')))
toy=pd.DataFrame(dict(site=[1,1],trip=['a','a'],batch=[0,0],compartment=['RootAdjacent','Surface']))
assert (b.block_effects(toy,np.array([[1,0,1],[0,1,1]]),b.PAIRS[0],True).values==[1,-1,0]).all()
assert weights(pd.Series([1,0,1]),pd.Series([1,1,2])).excess.sum()==0
x=pd.read_table('tests/P052/copies.tsv').query('f==True').set_index('g').sort_index()
assert len(x)==52 and x.hit.sum()==39 and x.hit.isna().sum()==2
x=x.groupby(level=0).agg({"hit":"max","family":"first"})
assert len(x)==51 and x.hit.sum()==39 and x.hit.isna().sum()==2
o=pd.read_table(b.INPUTS/'taxonomy_r232.tsv').set_index('genome').canonical_gtdb_r232_classification.str.split(';').str[3].loc[x.index]
w=weights(x.hit,o)
print(w.groupby(o).sum().iloc[:,:4])
assert o.nunique()==6 and sum(w.groupby(o).paired.nunique()==2)>=2
d,a,n,e=b.load()
assert not set(x.index)&e and set(x.index)<=set(n)
a[:,np.isin(n,list(e))]=0
a*=100/a.sum(1,keepdims=True)
A=a[:,pd.Index(n).get_indexer(x.index)]
for exact in [True,False]:
 t=d[d.batch_status=='complete'] if exact else d
 z=b.block_effects(t,A,b.PAIRS[0],exact)
 y=pd.DataFrame(z.values@w.values,index=z.index,columns=w.columns)
 assert np.allclose(y.total,y.paired+y.other+y.missing)
 ref=pd.read_table(root/'results/paired_examples_carrier_effects.tsv').query('contrast=="RS" and exact==@exact').set_index('family').loc[x.family.iloc[0]]
 assert len(y)==ref.sites>=30 and np.isclose(y.total.mean(),ref.points)
 bs=np.random.default_rng(284).integers(len(y),size=(10000,len(y)))
 lo,hi=np.quantile(y.values[bs].mean(1),[.025,.975],axis=0)
 print(exact,len(y),pd.DataFrame(dict(mean=y.mean(),low=lo,high=hi)),sep='\n')
 y.to_csv(out/f'sites{exact}.tsv',sep='\t')
 om=pd.DataFrame({k:z.mean().values@w.mul(o!=k,axis=0).values for k in sorted(set(o))},index=w.columns).T
 print(om.to_string())
 om.to_csv(out/f'omit{exact}.tsv',sep='\t')
