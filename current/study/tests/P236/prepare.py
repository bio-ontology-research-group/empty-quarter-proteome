import gzip,platform
import pandas as pd
from Bio import SeqIO
from Bio import __version__
print(platform.python_version(),pd.__version__,__version__)
x=pd.read_csv('../P235/counts.tsv',sep='\t')
x=x[x.type.isin(['H','NH'])].set_index('genome')
assert x.index.is_unique
t=pd.read_table('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz',keep_default_na=False)
h=t[(t.focal_family=='58Sr1__single_SemiBin_123::58Sr1_980504_63') & t.genome.isin(x.index) & (t.family==open('families').read().strip()) & (((t.offset==-1)&(t.strand=='-'))|((t.offset==1)&(t.strand=='+')))].set_index('genome')
assert h.index.is_unique and set(h.index)==set(x.index)
a=pd.read_table('calls.gz',header=None,keep_default_na=False)
assert a[6].is_unique and set(h.gene)<=set(a[6])
x['copiesH']=a.groupby(0).size()
for held,d in x.groupby('held'):
 y=d[d.copiesH>1]
 print(held,len(d),d.order.nunique(),len(y),y.order.nunique())
x.to_csv('availability.tsv',sep='\t')
r=SeqIO.to_dict(SeqIO.parse(gzip.open('members.gz','rt'),'fasta'))
print(len(r),len(a))
assert set(r)==set(a[6])
with open('pool.fa','w') as f,open('labels.tsv','w') as l:
 for b in sorted(x.index[x.held]):
  g=h.at[b,'gene']; s=r[g]
  print(g,x.at[b,'order'],h.at[b,'pfam'],len(s.seq),s.description.split('partial=')[1][:2],sep='\t',file=l)
  if 'partial=00' in s.description and set(s.seq)<=set('ACDEFGHIKLMNPQRSTVWY'):
   assert 3*(len(s.seq)+1)==h.at[b,'end']-h.at[b,'start']+1
   print('>'+g,s.seq,'>rev_'+g,s.seq[::-1],sep='\n',file=f)
