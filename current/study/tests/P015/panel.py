import pandas as pd
from pathlib import Path
R=Path('../../../analysis')
S=R/'sorting_draft/results/shortlist'
def read(p,**kw): return pd.read_csv(p,sep='\t',**kw)
j=read(S/'tracegas_group1l_neighbours.tsv').merge(read(R/'revision/annotations/reconciled_families.tsv.gz',usecols=['og','release_unassigned','members','mapped_members']),left_on='family',right_on='og',validate='1:1')
p=j[j.release_unassigned].copy()
assert len(j)==24 and len(p)==21
h=read(S/'hydrogenase_typed_genes.tsv.gz')
h=h[(h['class']=='1l') & h.family.str.contains('::',na=False)]
print(len(h),h.family.nunique(),p.members.sum(),p.mapped_members.sum())
p.to_csv('panel.tsv',sep='\t',index=False)
h.to_csv('partner.tsv',sep='\t',index=False)
pd.concat([p.family,h.family]).drop_duplicates().to_csv('ids',header=False,index=False)
