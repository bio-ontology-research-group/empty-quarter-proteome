import pandas as pd
a=pd.read_csv('../P058/copies.tsv',sep='\t')
x=a[a.f & a.hit.eq(1)&~a.g.isin(open('../P093/genomes').read().split())]
x=x[~x.g.duplicated(False)&x.full&x.order.notna()&x.order.ne('o__')].copy()
x['id']=x.g+'::'+x.c+'_'+(x.i+x.strand.map({'+':1,'-':-1})).astype(str)
w=pd.read_csv('../P058/window.gz',sep='\t',header=None,quoting=3,keep_default_na=False).set_index(6)
u=w.loc[x.id]
assert (u[14]=='Usp').all() and (u[5].values==x.strand.values).all()
print(len(x),x.order.nunique(),u[7].nunique())
assert len(x)>=30 and x.order.nunique()>=10 and u[7].nunique()>=6
x.to_csv('targets.tsv',sep='\t',index=False)
x.g.to_csv('genomes',index=False,header=False)
