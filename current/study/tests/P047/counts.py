import pandas as pd
d=[]
for i,p in enumerate(['discovery','holdout']):
 x=pd.read_table(p+'.tsv')
 t=pd.read_table('diag%d.tsv'%i)
 assert x.iloc[:,:9].equals(t.iloc[:,:9])
 print(len(t),t.status.value_counts(),t.type.value_counts())
 d.append(t[t.status=='ok'])
 for u in [t,t[t.flagged==0]]:
  v=u[(u.copies==1)&(u.status=='ok')]
  a=v.groupby('order').type.agg(['size',lambda x:sum(x=='I')])
  print(len(v),v.type.value_counts().to_dict(),a[a['size']>=5])
v=pd.concat(d,ignore_index=True)
print(len(v),pd.crosstab(v.ko,v.type),v.reverse.value_counts(),v.middle.str.split('::').str[0].nunique())
print(pd.crosstab(v.type,v.ctrltype),v[v.control!='-'].ctrltype.value_counts())
print(v[v.copies==1].query('control!="" and control!="-"').ctrltype.value_counts())
