import pandas as pd
print(pd.__version__)
hits={t[0] for l in open('near.dom') if not l.startswith('#') for t in [l.split()] if int(t[16])-int(t[15])+1>=64}
x=pd.read_table('matched.tsv',keep_default_na=False)
x['a']=x.near.isin(hits);x['c']=x.cn.isin(hits)
x.to_csv('results.tsv',sep='\t',index=False)
def summarize(z,omit=None):
 a=z.assign(A=z.a & (z.af!=omit),C=z.c & (z.cf!=omit))
 g=a.groupby(['order','bin','anchor'])[['A','C']].mean().groupby(level=[0,1]).mean()
 y=g.groupby(level=0).mean()
 y['diff']=y.A-y.C
 if omit:return y['diff'].mean()
 print('anchor,positive,AF,controls,positive,bins,orders',z.anchor.nunique(),z[z.a].anchor.nunique(),z.af.nunique(),z.control.nunique(),z[z.c].control.nunique(),len(g),len(y))
 print(y.mean(),y.iloc[::2]['diff'].mean(),y.iloc[1::2]['diff'].mean())
 w=(y['diff'].sum()-y['diff'])/(len(y)-1)
 print('loo',w.min(),w.max(),'positive orders',sum(y.A>0))
 return y
summarize(x).to_csv('orders.tsv',sep='\t')
for f in sorted(set(x[x.a].af)|set(x[x.c].cf)): print('zero',f,summarize(x,f))
print('diagnostic')
summarize(x[x.diag==1])
