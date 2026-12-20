from Bio.SeqIO.FastaIO import SimpleFastaParser
import pandas as pd,gzip
p=pd.read_table('panel.tsv').set_index('family')
h=pd.read_table('partner.tsv').set_index('gene').family.to_dict()
a,b={},{}
with open('map.tsv','w') as m,open('query.fa','w') as w:
 for head,s in SimpleFastaParser(gzip.open('members.gz','rt')):
  if ' ' not in head:
   assert not s
   f=head
   continue
  g=head.split()[0]
  s=s.removesuffix('*')
  ok='partial=00' in head and not set(s)-set('ACDEFGHIKLMNPQRSTVWY')
  print(f,g,int(ok),len(s),sep='\t',file=m)
  if f in p.index: a[g]=s
  elif g in h:
   assert h[g]==f
   b[g]=s
  else:continue
  print('>'+g,s,sep='\n',file=w)
assert len(a)==751 and len(b)==788
x=next(v for v in a.values() if len(v)>100)
y=next(v for v in b.values() if len(v)>500)
open('toy.fa','w').write(f'>self\n{x}\n>both\n{x}{y}\n>partner\n{y}\n')
open('probe.fa','w').write(f'>x\n{x}\n>y\n{y}\n')
