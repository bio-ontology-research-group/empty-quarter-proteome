import pandas as pd
def classify(x):
 return ('C' not in x and '?' not in x and '-' not in x,'C' not in x,set(x)<=set('VI'))
assert [classify(x) for x in ['VI','VA','V?','I-','C?']]==[(True,True,True),(True,True,False),(False,True,False),(False,True,False),(False,False,False)]
d=pd.concat(pd.read_table('../P046/'+str(i)+'.tsv',keep_default_na=False).assign(split=i) for i in [0,1,-1])
ids=dict((g,b) for b,g in map(str.split,open('../P046/ids')))
assert len(ids)==len(d)==d.gene.nunique()==996 and d.gene.map(ids).eq(d.genome).all()
s=pd.read_table('../P131/results.tsv',keep_default_na=False).set_index('gene').aa
assert set(s.index)==set(d[d.pair!='?'].gene)
d['state']=d.gene.map(s).fillna('?')
rows=[]
for b,u in d.groupby('genome'):
 assert u.copies.eq(len(u)).all() and len(u[['order','split','flag']].drop_duplicates())==1
 if len(u)==1:continue
 x=''.join(sorted(u.state))
 rows.append([b,u.order.iloc[0],u.split.iloc[0],u.flag.iloc[0],x,'?' not in x,'-' in x,*classify(x)])
r=pd.DataFrame(rows,columns='bin order split flag calls complete unresolved lower upper allVI'.split())
r.to_csv('bins.tsv',sep='\t',index=False)
for f in [r,r[~r.flag]]:
 for label,g in [('overall',f),*f.groupby('split')]:
  print(label,len(g),g.complete.sum(),g.unresolved.sum(),g.lower.sum(),g.upper.sum(),g.allVI.sum(),round(g.lower.mean(),4))
 q=f.groupby('order').lower.agg(['size','sum','mean'])
 print(q[q['size']>=5])
