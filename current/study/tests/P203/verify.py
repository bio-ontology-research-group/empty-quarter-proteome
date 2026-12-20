from Bio import SeqIO
from collections import Counter
import gzip,csv
rows=list(csv.reader(open('pairs.tsv'),delimiter='\t'))
wanted={i for r in rows for i in r[3:5]}
raw={}
with gzip.open('members.gz','rt') as h:
 for r in SeqIO.parse(h,'fasta'):
  if r.id in wanted:
   assert 'partial=00' in r.description
   raw[r.id]=(str(r.seq).rstrip('*'),r.description.split()[-1])
aln={r.id:str(r.seq).upper() for r in SeqIO.parse('ma.fa','fasta')}
anchor=aln['5HA8']
idx=[j for j,c in enumerate(anchor) if c!='-'][103:108]
assert anchor[idx[0]]+anchor[idx[-1]]=='QC'
obs=[]
for order,q,sim,x,y,og,tv,a,b in rows:
 assert x.split('::')[0]==y.split('::')[0] and raw[x][1]==open('../P042/ids').read().strip()!=raw[y][1]==og
 for i,j in [(x,a),(y,b)]:
  assert raw[i][0]==aln[i].replace('-','')
  assert len(aln[i][:idx[0]].replace('-',''))==int(j)-1
  assert len(aln[i][idx[0]:idx[-1]+1].replace('-',''))==5 and aln[i][idx[-1]]=='C'
 obs.append((aln[x][idx[0]],aln[y][idx[0]]))
print(len(set(r[0] for r in rows)),Counter(r[5] for r in rows))
if len(rows)>=12 and len(set(r[5] for r in rows))>=4:
 for z in [obs[::2],obs[1::2],obs]:print(Counter(z))
