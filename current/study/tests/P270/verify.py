import pandas as p,numpy as np
x=p.read_csv('data.tsv',sep='\t',header=None)
y=p.read_csv('independent/cases.tsv',sep='\t')
assert set(zip(x[1],x[0],x[5],x[7],x[6]))==set(map(tuple,y.values)) and len(x)==len(y)==351
w=p.read_csv('../P058/window.gz',sep='\t',header=None,quoting=3,index_col=6)
a,b=[w.loc[x[i]].reset_index() for i in [2,3]]
assert (a[5]==b[5]).all() and (b[2]-a[2]==a[5].map({'+':1,'-':-1})).all()
assert (np.maximum(a[3],b[3])-np.minimum(a[4],b[4])-1==x[7]).all()
for k,y in [('all',x),('length',x[x[6].between(450,1350)]),('nonoverlap',x[x[7]>=0])]:
 z=y.groupby([0,5])[7].median().unstack().dropna()
 d=z[0]-z[1]
 assert np.allclose(d,p.read_csv(k+'.tsv',sep='\t',header=None)[5])
 print(k,len(z),y[y[0].isin(z.index)][5].value_counts().to_dict(),d.median(),(d>0).sum(),d.sort_values().tolist())
print(p.__version__,np.__version__)
