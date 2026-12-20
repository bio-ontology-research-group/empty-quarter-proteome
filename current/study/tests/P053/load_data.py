from Bio import SeqIO
import pandas as pd,gzip
D=pd.read_table('targets').set_index('gene_n')
aa='ACDEFGHIKLMNPQRSTVWY'
seq={}
for r in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
 if r.id in D.index and len(r.seq):
  assert r.id not in seq
  s=str(r.seq).removesuffix('*')
  seq[r.id]=s if 'partial=00' in r.description and set(s)<=set(aa) else None
D['s']=D.index.map(seq)
print(len(seq),D.s.isna().sum())
D=D[~D.g.isin(D[D.s.isna()].g)]
print(D.groupby('order').g.nunique())
assert len(D.g.unique())>=25 and (D.groupby('order').g.nunique()>=2).sum()>=4
