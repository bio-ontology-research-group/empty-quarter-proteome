import pandas as pd,sys
from pathlib import Path
print(sys.version,pd.__version__)
def unique(a,b):return a==b==1
assert unique(1,1) and not unique(1,2) and not unique(2,1)
p=Path('../analysis/sorting_draft')
a='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
b='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
t=pd.read_table(p/'inputs/taxonomy_r232.tsv',index_col='genome').canonical_gtdb_r232_classification.str.split(';',expand=True)
w=pd.read_table(p/'results/shortlist/shortlist_loci_genes.tsv.gz',usecols=['genome','focal_family','offset','family','contig','index','focal_index','gene','strand'])
def pairs(x,y):
 d=w[(w.focal_family==x)&(w.family==y)&(w.offset.abs()<=4)]
 return {(g,c,i,j) for g,c,i,j in d[['genome','contig','focal_index','index']].values}
s=pairs(a,b)
assert s=={(g,c,j,i) for g,c,i,j in pairs(b,a)} and len(s)==28
d=t.loc[sorted(set(r[0] for r in s)),[3,4,5]].copy()
d.columns=['order','family','genus']
assert len(d)==27
for x,n,k in [(a,'duf',47),(b,'chr',159)]:
 z=w[(w.focal_family==x)&(w.offset==0)]
 assert z.gene.is_unique and z.genome.nunique()==k
 d[n]=z.genome.value_counts()
d['single']=[unique(i,j) for i,j in zip(d.duf,d.chr)]
d.to_csv('tests/P276/linked.tsv',sep='\t')
for u in (d,d[d.single]):
 print(len(u),u.replace({'genus':{'g__':None},'family':{'f__':None}}).groupby('order').agg({'genus':'nunique','family':'nunique','single':'size'}))
 print(u.family.value_counts())
