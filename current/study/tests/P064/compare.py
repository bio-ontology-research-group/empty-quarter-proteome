import pandas as pd
a,b=[pd.read_table(f,index_col=0).sort_index() for f in ('results.tsv','review/independent.tsv')]
assert a.index.equals(b.index)
for x,y in [('order','order'),('pass90','pass90'),('abc','win'),('bac','reverse'),('exact','exact'),('local','local'),('d','any')]:
 assert (a[x].astype(bool if x in ['local','d'] else object)==b[y]).all()
print('all fields match',len(a))
