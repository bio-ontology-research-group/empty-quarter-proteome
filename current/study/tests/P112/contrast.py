import pandas as pd,sys
print(sys.version,pd.__version__)
def gap(t):
 return t[1]-t[0]
toy=pd.DataFrame({0:[0,1],1:[0,1]})
assert gap(toy).mean()==0 and (toy[1]@[1,3]-toy[0]@[3,1])/4==.5
x=pd.read_csv('../P110/diag.tsv',sep=' ')
assert x.bin.nunique()==len(x)==90
x['strict']=x.anyABC*(x[['nB','nC','nKO']]==1).all(axis=1)
for y in ['anyABC','strict']:
 a=x.groupby('discovery')[y].agg(['sum','size'])
 print(y,a)
 u=x[x.order!='?'].groupby(['order','discovery'])[y].agg(['sum','size']).unstack().dropna().astype(int)
 n=u['size']
 assert len(n)>=6 and n.sum().min()>=30
 d=gap(u['sum']/n)
 u['difference']=d
 print(u.to_string())
 u.to_csv(y+'.csv')
 print(n.sum(),u['sum'].sum())
 print('restricted',gap(u['sum'].sum()/n.sum()),'equal',d.mean(),'min weighted',d@n.min(axis=1)/n.min(axis=1).sum())
 print('omit', (d.sum()-d)/(len(d)-1))
