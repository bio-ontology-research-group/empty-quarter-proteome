import pandas as pd
p='../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz'
x=pd.read_table(p,keep_default_na=False)
x=x[x.focal_family=='58Sr1__single_SemiBin_123::58Sr1_980504_63']
a=pd.read_table('../P235/counts.tsv')
a=a[a.type!='?'].set_index('genome')
s=x[x.offset==0].set_index('genome').loc[a.index]
assert (a.gene==s.gene).all()
y=x[x.genome.isin(a.index)&(x.offset.abs()==1)].copy()
y=y[(y.offset==y.genome.map(s.strand).map({'+':-1,'-':1}))&(y.strand!=y.genome.map(s.strand))]
assert y.genome.is_unique
y[['genome','gene']].sort_values('gene').to_csv('ids',sep='\t',header=False,index=False)
print(a.groupby('held').size(),y.genome.map(a.held).value_counts())
