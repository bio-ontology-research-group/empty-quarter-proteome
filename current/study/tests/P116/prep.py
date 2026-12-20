from Bio import SeqIO
import csv,gzip
from collections import Counter
for m,g in [('gramp','POSITIVE'),('gramn','NEGATIVE')]:
 data=list(csv.reader(open('pilot.'+m),delimiter='\t'))
 assert Counter(r[0] for r in data if r[2]=='Chain')==Counter(s.id for s in SeqIO.parse('pilot.fa','fasta'))
 n=Counter(r[0].split('_')[1] for r in data if r[0].startswith(g) and r[2]=='Signal peptide')
 print(m,n)
 assert n['SP']>=15 and max(n['NC'],n['TM'])<=4
calls={r['id']:r for r in csv.DictReader(open('../P043/calls.tsv'),delimiter='\t') if int(r['complete'])}
with open('target.fa','w') as f:
 for s in SeqIO.parse(gzip.open('../P043/members.gz','rt'),'fasta'):
  if s.description==s.id or s.id not in calls:continue
  r=calls.pop(s.id)
  x=str(s.seq).rstrip('*')
  assert 'partial=00' in s.description and x.startswith('M') and not set(x)-set('ACDEFGHIKLMNPQRSTVWY') and r['ga']=='1' and len(x)==int(r['length']),s.id
  print('>'+s.id,x,'>rev'+s.id,x[0]+x[1:][::-1],sep='\n',file=f)
assert not calls
