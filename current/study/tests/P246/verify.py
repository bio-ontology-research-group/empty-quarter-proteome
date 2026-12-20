import pandas as pd
def read(n):return pd.read_table(n+'.tsv')
x=read('../P239/pairs').query('focal').set_index('bin')
d=read('../P243/panel').query('copies==1').set_index('genome')
assert x.loc[d.index].anchor.eq(d.gene).all() and x.loc[d.index].near.eq(d.near).all()
f=read('families')
assert len(f)==54 and f[['0','1']].sum().sum()==124
q=read('sequence')
assert len(q)==(f['0']*f['1']).sum()==97 and q.coverage.min()>=.7
assert x.loc[q.pos].hit.all() and not x.loc[q.neg].hit.any()
b=q.query('identity>=.7')
assert len(b)==1
for g in [b.pos.iloc[0],b.neg.iloc[0]]:
 print(g,b.identity.iloc[0])
 for l in open('../P243/train.dom'):
  if l.startswith(x.loc[g].near+' '):print(l.strip())
