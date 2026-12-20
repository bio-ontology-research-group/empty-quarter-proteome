from Bio import SeqIO
import random,gzip,collections,csv
rng=random.Random(104)
seq=SeqIO.to_dict(SeqIO.parse(gzip.open('members.gz','rt'),'fasta'))
assert set(seq)==set(open('ids').read().split()) and len(seq)==66
def hit(x):return x[:50].find('KIGGT')+1
assert hit('X'*45+'KIGGT')==46 and not hit('X'*46+'KIGGT')
count=collections.Counter()
shuf=0
with open('positions.tsv','w') as f:
 for r in csv.reader(open('pairs.tsv'),delimiter='\t'):
  for i in [3,7]:
   x=str(seq[r[i+3]].seq).rstrip('*')
   assert float(r[i+1])-len(x) in (0,1)
   pos=hit(x)
   count[i,r[i],bool(pos),float(r[i+1])>float(r[11-i]),'TGGIK' in x[:50]]+=1
   print(r[0],r[1],i,r[i],r[i+3],len(x),pos,sep='\t',file=f)
   for _ in range(1000):shuf+=bool(hit(''.join(rng.sample(x[:50],50))))
print(count,shuf)
