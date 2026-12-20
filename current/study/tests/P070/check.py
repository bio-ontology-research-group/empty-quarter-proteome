import pandas as pd,gzip
from pathlib import Path
d=Path('tests/P070')
x=pd.read_csv(d/'master',sep=' ',names=['family','id','genome','ctg','j'])
assert (x.id==x.genome+'::'+x.ctg+'_'+x.j.astype(str)).all()
assert set(zip(x.family,x.id))==set(tuple(l.split()) for l in open(d/'hits'))
assert x.id.is_unique
x=x[x.genome!='V42PRr2__single_SemiBin_33']
c=pd.read_table(d/'all.tsv')
a=x[x.family.isin(c.family)]
n=x[~x.family.isin(c.family)]
assert a.family.nunique()==10 and n.family.nunique()==18
a=a[a.genome.isin(n.genome)].copy()
pos=set(gzip.open(d/'positions.gz','rt').read().splitlines())
a['ok']=[all(f'{g}::{t}_{j+i}' in pos for i in range(-5,6)) for g,t,j in zip(a.genome,a.ctg,a.j)]
for sub in [a,a[a.ok]]:
 print(len(sub),sub.genome.nunique(),len(sub.drop_duplicates(['family','genome'])))
 pairs=sub.merge(n,on=['genome','ctg'])
 print(pairs[(pairs.j_x-pairs.j_y).abs()<=5].to_string(index=False))
 print(sub.groupby('family').genome.nunique())
print(pd.__version__)
