from pilot import *
import pandas as pd,gzip,pathlib
b=pathlib.Path('../../../analysis')
s=b/'sorting_draft'
f=open('ids').read().strip()
t=pd.read_table(s/'inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1]
bad=set(open(b/'revision/flags/mag_exclusion_union.txt').read().split())
w=pd.concat([x[x.focal_family==f] for x in pd.read_table(s/'results/shortlist/shortlist_loci_genes.tsv.gz',chunksize=40000)])
z=w[w.offset==0].set_index('gene')
rows=[]
with gzip.open('members.gz','rt') as h:
 assert next(h).strip()=='>'+f
 for r in SeqIO.parse(h,'fasta'):
  a=z.loc[r.id]
  q=str(r.seq).rstrip('*')
  p=re.search('partial=(..)',r.description)[1]
  n=w[(w.genome==a.genome)&(w.contig==a.contig)&(w.focal_index==a.focal_index)&(w.offset==(1 if a.strand=='+' else -1))]
  assert len(n)<=1
  g='missing'
  if len(n):
   u=n.iloc[0]
   g='other'
   if u.strand==a.strand:
    if u.family==f[:-1]+'1':g='ranked'
    elif u.eggnog_og=='COG3544':g='broad'
  use=p=='00' and not set(q)-set('ACDEFGHIKLMNPQRSTVWY') and (z.genome==a.genome).sum()==1 and g!='missing'
  rows.append([r.id,a.genome,t[a.genome].split(';')[4],a.genome in bad,g,p,use,len(q),sites(q),len(sites(q)),len(sites(q[::-1])),a.pfam])
d=pd.DataFrame(rows,columns='gene genome tax flag context partial use length sites count reverse pfam'.split())
assert set(d.gene)==set(z.index) and len(d)==len(z)==64
d.to_csv('calls.tsv',sep='\t',index=False)
print(d.groupby(['context','partial','count']).size())
print('reverse',d.reverse.value_counts())
for x in [d[d.use],d[d.use&~d.flag]]:
 print(x.groupby(['context','count']).length.agg(['size','min','max']))
 a=x.groupby(['tax',x.context=='ranked'])['count'].apply(lambda v:(v==2).mean()).unstack().dropna()
 print(a)
 if len(a)>=5:
  y=a[True]-a[False]
  print(y.mean(),(y.sum()-y).agg(['min','max'])/(len(y)-1))
