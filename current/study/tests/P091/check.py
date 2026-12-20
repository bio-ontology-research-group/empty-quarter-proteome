import pandas as pd, re
from xml.etree import ElementTree as ET
for row in ET.parse('literature/P091/PMC5541158.xml').iter('tr'):
 if 'K07301' in ''.join(row.itertext()): print(list(row.itertext()))
p='../analysis/sorting_draft/'
t=pd.read_csv(p+'inputs/taxonomy_r232.tsv',sep='\t',index_col=0).iloc[:,2].str.extract('g__([^;]+)',expand=False)
u=pd.read_csv(p+'results/shortlist/shortlist_loci_genes.tsv.gz',sep='\t')
v=u[u.focal_family.isin(open('tests/P036/ids').read().split())].copy()
v=v[(v.gene.str.split('_').str[-1].astype(int)-v.focal_index).abs()<=1]
v['flag']=v.pfam.str.contains(r'(?:^|,)Na_H_antiport_1(?:,|$)') & (v['index']!=v.focal_index)
c=v[v['index']==v.focal_index].groupby(['genome','focal_family']).size().unstack().fillna(0)
s=c[(c==1).all(axis=1)].index
w=v[v.genome.isin(s)]
q=w.groupby('genome').gene.nunique()
r=w.groupby(['genome','focal_family']).flag.any().groupby(level=0).sum().eq(1)
b=pd.DataFrame(dict(genus=t.reindex(q[q==6].index),flag=r.loc[q[q==6].index].astype(int))).dropna().sort_index().drop_duplicates('genus')
a=pd.read_csv('tests/P091/blind.tsv',sep='\t',names=['genome','genus','flag'],index_col=0)
assert b.equals(a)
print(len(s),len(b),b.flag.sum(),pd.__version__)
