import pandas as pd
p=pd.read_table('../P243/panel.tsv')
z=pd.read_table('../P243/results.tsv')
a=pd.read_table('../P239/pairs.tsv').query('focal and hit').rename(columns={'anchor':'gene'})
b=pd.read_table('../P241/results.tsv').query('A').rename(columns={'focal':'gene'})
key=['gene','near']
prior=pd.concat([a[key],b[key]]).drop_duplicates()
r=p.query('copies==1').merge(a[key],on=key)
t=z[z.hit][key]
assert len(p)==len(r)+len(z)+73
u=pd.concat([r[key],t]).merge(prior,how='outer',indicator=True)
print(u._merge.value_counts())
print(len(r),len(t),len(t.merge(prior)),len(r.merge(prior)))
assert len(t.merge(prior))==17 and len(r)==57
