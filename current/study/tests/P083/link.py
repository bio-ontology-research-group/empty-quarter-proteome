import gzip,pandas as pd
p=pd.read_table('results.tsv')
a=p.family_n.value_counts().index[0]
b=p.family_c.iloc[0]
g={}
for line in gzip.open('../../../analysis/sorting_draft/inputs/og_by_species.tsv.gz','rt'):
 if line.startswith((a+'\t',b+'\t')):
  i,n,s=line.rstrip().split('\t')[:3]
  g[i]=set(s.split(','))
  print(i,n,len(g[i]))
u=set(p[p.family_n==a].genome)
assert u<=g[a]&g[b]
print(a,len(g[a]),len(g[b]),len(g[a]&g[b]),len(u))
print(p[p.both==True].groupby('family_n').size().sum(),p.longer.sum(),len(set(p[p.both==True].family_n)))
from Bio import SeqIO
v={a:set(),b:set()}
for r in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
 if not len(r.seq):key=r.id
 elif key in v:v[key].add(r.id.split('::')[0])
assert v==g
assert (len(g[a]),len(g[b]),len(g[a]&g[b]),len(u))==(95,159,89,82)
print('catalogue agrees')
