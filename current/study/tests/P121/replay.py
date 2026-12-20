import re,random,statistics
from Bio.SeqUtils import seq1
from Bio.SeqUtils.ProtParamData import kd
from Bio.SeqIO.FastaIO import SimpleFastaParser as fasta
from pathlib import Path
src=Path('../../literature/P121')
ref=next(fasta(open(src/'archived.fa')))[1]
pdb=seq1(''.join(''.join(l.split()[4:]) for l in open(src/'7VW0.pdb') if l.startswith('SEQRES') and l.split()[2]=='A'))
assert ref[37:] in pdb
print('Reference',[(m.start()+1,m.group()) for m in re.finditer('M..HH|M..M..MH..MM',ref)])
keys={k for f,k,x in map(str.split,open('../P008/map.tsv')) if f.endswith('::49Dr2_360159_21') and x=='1'}
r=random.Random(921)
hits=expected=anyhit=0
def match(w):
 z=[round(kd[x]*10) for x in w]
 s=sum(z[:19])
 for i in range(19,37):
  if s>=304:return True
  s+=z[i]-z[i-19]
 return s>=304
for k,s in fasta(open('../P008/eq.fa')):
 if k not in keys:continue
 assert not re.search('M..M..MH..MM',s)
 positions=[j for j in range(len(s)-4) if s[j]=='M' and s[j+3:j+5]=='HH']
 anyhit+=bool(positions)
 if len(positions)!=1:continue
 i=positions[0];w=list(s[i-42:i-5]);assert len(w)==37
 hits+=match(w)
 for _ in range(200):
  r.shuffle(w);expected+=match(w)
print(len(keys),anyhit,hits,expected/(len(keys)*200))
assert (len(keys),anyhit,hits)==(274,270,269) and abs(expected/(len(keys)*200)-.229)<.01
