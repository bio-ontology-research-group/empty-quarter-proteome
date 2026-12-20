from Bio.SeqIO.FastaIO import SimpleFastaParser
import gzip
seen=set()
with open('both.fa','w') as f,gzip.open('members.gz','rt') as h:
 for header,s in SimpleFastaParser(h):
  i,*_,og=header.split()
  s=s.rstrip('*')
  if 'partial=00' not in header or set(s)-set('ACDEFGHIKLMNPQRSTVWY'):continue
  assert i not in seen
  seen.add(i)
  f.write(f'>{i} {og}\n{s}\n>rev{i}\n{s[::-1]}\n')
print(len(seen))
