import pandas as pd
from pathlib import Path
p=Path('tests/P279')
i=pd.read_table(p/'independent/details.tsv').set_index('genome').sort_index()
x=pd.concat([pd.read_table(p/(s+'.tsv')) for s in ['discovery','evaluation']])
for j,k in enumerate(['first','second','third','last']):
 z=x[x.pos==j-3].set_index('genome').sort_index()
 assert z.gene.equals(i[k]) and z.order.equals(i.order) and z.strand.equals(i.strand)
 if j==1:assert z.family.equals(i.second_family) and (z.length==i.second_length_nt).all()
d=i.order=='o__Mycobacteriales'
f=i[d].second_family.mode()[0]
r=(i.second_family==f).groupby(i.order).agg(['sum','size'])
assert r.values.tolist()==[[1,1],[6,8],[0,1],[3,5],[1,1]]
assert i.second_family.nunique()==5
r.to_csv(p/'numbers.tsv',sep='\t')
print(r)
