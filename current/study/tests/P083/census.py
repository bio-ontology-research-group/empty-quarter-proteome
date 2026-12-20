import pandas as pd
p='../../../analysis/sorting_draft/'
t=pd.read_table(p+'inputs/taxonomy_r232.tsv').set_index('genome').canonical_gtdb_r232_classification.str.split(';').str[3]
d=pd.read_table(p+'results/shortlist/shortlist_loci_genes.tsv.gz',low_memory=False)
d=d[d.focal_family=='T5Sr2__self_SemiBin_354::T5Sr2_657355_12']
k=['genome','contig','focal_index','strand']
c=d[d.offset==0].copy()
assert len(c)==167 and c.genome.nunique()==159
c['offset']=c.strand.map({'+':-1,'-':1})
x=c.merge(d[d.eggnog_og=='COG4275'],on=k+['offset'],suffixes=('_c','_n'),validate='1:1')
x['order']=x.genome.map(t)
assert len(x)==149
print(x.groupby('family_n').genome.agg(['size','nunique']),x.order.value_counts())
x.to_csv('pairs',sep='\t',index=False)
print(*sorted(set(x.family_c)|set(x.family_n)),sep='\n',file=open('ids','w'))
a=x.family_n.value_counts().index[0]
y=c.merge(d[d.family==a],on=k+['offset'],suffixes=('_c','_n'),validate='1:1')
print(y.groupby('eggnog_og_n').genome.agg(['size','nunique']))
print(len(y),y.genome.nunique())
print(y.loc[y.eggnog_og_n!='COG4275',['gene_n','gene_c']].to_string(index=False))
assert set(y[y.eggnog_og_n=='COG4275'].gene_n)==set(x[x.family_n==a].gene_n)
assert (len(y),y.genome.nunique())==(87,86)
