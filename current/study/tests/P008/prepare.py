from Bio.SeqIO.FastaIO import SimpleFastaParser as fasta
from pathlib import Path
import gzip
r=Path('../../../analysis/revision/discovery')
def good(h,s):
 return 'partial=00' in h and not set(s)-set('ACDEFGHIKLMNPQRSTVWY')
with open('eq.fa','w') as w,open('map.tsv','w') as m:
 for h,s in fasta(gzip.open('members.gz','rt')):
  if ' ' not in h:
   assert not s
   family=h
   continue
  k=h.split()[0]
  s=s.removesuffix('*')
  print(family,k,int(good(h,s)),sep='\t',file=m)
  if good(h,s):print('>'+k,s,sep='\n',file=w)
s=next(fasta(open('eq.fa')))[1]
open('toy.fa','w').write('>self\n'+s+'\n>reverse\n'+s[::-1]+'\n')
open('one.fa','w').write('>query\n'+s+'\n')
matched={int(k):v for k,v in fasta(open(r/'raw/matched.faa'))}
selected={int(l.split()[0]) for l in open(r/'results/matches.tsv')}
matched={k:matched[k] for k in selected}
i=j=0
files=sorted((r/'raw/mags').glob('*.faa'))
assert len(files)==96
with open('ng.fa','w') as w,open('matched.ids','w') as m:
 for file in files:
  for h,s in fasta(open(file)):
   k=h.split()[0]
   assert k.split(':')[0]==file.stem
   s=s.removesuffix('*')
   if good(h,s):
    j+=1
    print('>'+k,s,sep='\n',file=w)
   if i in matched:
    assert good(h,s) and matched[i]==s
    print(k,file=m)
   i+=1
print(i,j,len(matched))
assert i==359985 and len(matched)==2398
