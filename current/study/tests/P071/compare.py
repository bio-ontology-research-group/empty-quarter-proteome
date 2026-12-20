import pandas as pd
def read(n):return pd.read_csv('tests/P071/'+n,sep='\t',index_col=0).sort_index()
x,y=read('counts.tsv'),read('independent/check.tsv')
assert len(x)==38 and x.index.equals(y.index)
for a,b in zip(['full','near','far','total','order','strict'],['complete','near','far','total','order','strict']):
 assert (x[a]==y[b]).all(),a
assert (x.offset.where(x.offsetFull==1,-1)==y['shift']).all()
z=x[x.full==1]
assert (z.near==z.completeNear).all() and (z.far>0).sum()==22 and len(z)==26
print(z.groupby('order').near.value_counts())
