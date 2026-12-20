import gzip,sys,Bio,collections
from Bio.SeqIO.FastaIO import SimpleFastaParser
print(sys.version,Bio.__version__)
a=dict(l.split() for l in gzip.open('map.gz','rt'))
m=open('../P043/ids').read().strip()
n=collections.Counter()
with gzip.open('members.gz','rt') as f,open('both.fa','w') as o,open('coverage.tsv','w') as t:
 for title,seq in SimpleFastaParser(f):
  i=title.split()[0];fam=a.pop(i);g=i.split('::')[0]
  s=seq.removesuffix('*')
  ok='partial=00' in title and not set(s)-set('ACDEFGHIKLMNPQRSTVWY')
  n[g,ok]+=1
  if ok:print('>'+i,s,'>rev'+i,s[::-1],sep='\n',file=o)
  if fam==m:assert ok
 assert not a
 for g in sorted(open('ids').read().split()):
  assert n[g,True]
  print(g,n[g,True],n[g,False],file=t,sep='\t')
print(sum(n.values()),sum(v for (g,k),v in n.items() if k))
