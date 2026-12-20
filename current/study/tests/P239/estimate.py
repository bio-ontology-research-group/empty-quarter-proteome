import pandas as pd
q=pd.read_table('pairs.tsv')
def summary(q,drop=None):
 q=q.assign(h=q.hit&(q.nf!=drop))
 t=q[q.focal].set_index('bin')[['order','held','h']]
 c=q[~q.focal]
 t['ctrl']=c.groupby('bin').h.mean()
 t['diff']=t.h-t.ctrl
 t['lower']=t.h-t.ctrl.fillna(1)
 t['upper']=t.h-t.ctrl.fillna(0)
 v=t.dropna()
 w=v.groupby(['held','order'])[['h','ctrl','diff']].mean()
 print('omit',drop,'diff',w['diff'].mean())
 if drop:return
 print('counts',len(v),v.h.sum(),len(c),c.h.sum(),len(w))
 print(w.mean(),w.groupby(level=0).mean())
 print('directions',w['diff'].gt(0).sum(),w['diff'].lt(0).sum())
 loo=(w['diff'].sum()-w['diff'])/(len(w)-1)
 print('loo',loo.min(),loo.max(),'bounds',t.groupby('order')[['lower','upper']].mean().mean())
 return w
summary(q).to_csv('orders.tsv',sep='\t')
for fam in q[q.hit].nf.unique():summary(q,fam)
print('diagnostic')
summary(q[q.diag])
