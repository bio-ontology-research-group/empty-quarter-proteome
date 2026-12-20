import pandas as pd,itertools,gzip
x=pd.read_table('tests/P036/calls.tsv').query('rev==0').copy()
x['g']=x.id.str.split('::').str[0]
x['c']=x.id.str.rsplit('_',n=1).str[0]
x['i']=x.id.str.rsplit('_',n=1).str[1].astype(int)
r=x.query('label=="M32"').merge(x.query('label=="M33"'),on='g')
m=r[(r.c_x==r.c_y)&((r.i_x-r.i_y).abs()<=4)]
print(m[['id_x','id_y']].to_string(index=False))
b=pd.read_table('tests/P039/bins.tsv')
assert set(b.genome)==set(r.g) and set(b.genome[b.linked==1])==set(m.g)
print(pd.crosstab([b.completeA,b.completeB],b.linked))
print('max omission',max(t.upper.mean() for k in b.order.dropna().unique() if len(t:=b[b.order!=k])))
from pathlib import Path
src=Path('../analysis/sorting_draft')
p=src/'inputs'
t=pd.read_table(p/'genome_traits.tsv',index_col=0)
assert set(t.index[t.completeness<90])|set(open(p/'gunc_pg3_not_pass.txt').read().split())==set(open(p/'excl_pass90.txt').read().split())
q=pd.read_table(p/'q4_species_pref.tsv',index_col=0)
print('quality shared with geographic data',len(set(b.genome)&set(q.index[q.km_all_nsite>=10])-set(open(p/'excl_pass90.txt').read().split())))
f=pd.read_table(src/'results/shortlist/shortlist_loci_genes.tsv.gz',usecols=['focal_family','genome','contig','focal_index','offset','index'])
f=f[f.genome.isin(b.genome)&f.focal_family.isin(open('tests/P036/ids').read().split())]
a=f.groupby(['genome','focal_family','contig','focal_index'])['offset'].apply(lambda x:set(range(-4,5))<=set(x)).groupby(level=[0,1]).all().unstack()
assert (a.values==b.set_index('genome').loc[a.index,['completeA','completeB']].values).all()
print('flanks verified')
