import pandas as pd
p='../../../analysis/sorting_draft/'
a=pd.read_csv(p+'results/shortlist/shortlist_loci_genes.tsv.gz',sep='\t',keep_default_na=False)
b=a[(a.offset==0)&a.gene.str.contains('::')].copy()
x=b[b.family.str.endswith('::F27Dr1_263647_7')].copy()
y=b[b.family.str.endswith('::F33PRr1_1456961_16')].copy()
x['pos']=x['index']+x.strand.map({'+':-1,'-':1})
z=x.merge(y,left_on=['genome','contig','strand','pos'],right_on=['genome','contig','strand','index'])
assert set(zip(z.gene_x,z.gene_y))==set(tuple(l.split()) for l in open('pairs'))
g=set(x.genome)&set(y.genome)
print(len(x),len(y),x.genome.nunique(),y.genome.nunique(),len(g),len(z),z.genome.nunique())
print(z.strand.value_counts())
t=pd.read_csv(p+'inputs/taxonomy_r232.tsv',sep='\t').set_index('genome').iloc[:,-1].str.split(';').str[3]
u=a[a.focal_family.isin(x.family)&a.genome.isin(x.genome[~x.genome.duplicated(False)])&a.offset.abs().le(2)].copy()
u['dir']=u.genome.map(x.drop_duplicates('genome').set_index('genome').strand)
v=u[(u.groupby('genome').gene.transform('size')==5)&(u.offset==u.dir.map({'+':-1,'-':1}))&(u.strand==u.dir)]
m=v.family.isin(y.family)
q=~v.genome.isin(u.loc[u.family.isin(y.family)|u.pfam.str.contains('MR_MLE'),'genome'])
d=pd.concat([v[m].genome.map(t).value_counts(),v[q].genome.map(t).value_counts()],axis=1)
print(d[(d>=3).all(axis=1)])
print(len(v),m.sum(),q.sum())
