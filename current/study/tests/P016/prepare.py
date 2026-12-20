from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from Bio import SeqIO
import random,csv
d=MMCIF2Dict('../../literature/P016/model.cif')
seq={}
for i,a in zip(d['_entity_poly_seq.entity_id'],d['_entity_poly_seq.mon_id']):
 k=chr(64+int(i));seq[k]=seq.get(k,'')+seq1(a)
assert seq['F']==seq['G'] and seq['H']==seq['I'] and len(set(seq.values()))==7
r=random.Random(1601)
with open('anchors.fa','w') as f,open('test.fa','w') as t:
 for k in 'ABCDE':
  s=seq[k]
  print(k,len(s),s)
  print('>'+k,s,sep='\n',file=t)
  print('>rev'+k,s[::-1],sep='\n',file=t)
  print('>'+k,s,sep='\n',file=f)
  for n in range(199):
   a=''
   for i in range(0,len(s),10):
    b=list(s[i:i+10]);r.shuffle(b);a+=''.join(b)
   print('>'+k+str(n),a,sep='\n',file=f)
for p in SeqIO.parse('../../literature/P016/ortiz/locus.faa','fasta'):
 for k,s in seq.items():
  if s in str(p.seq):print(k,p.id,len(p),str(p.seq).index(s))
ids={x['gene'] for x in csv.DictReader(open('../P015/labels.tsv'),delimiter='\t')}
assert SeqIO.write((p for p in SeqIO.parse('../P015/query.fa','fasta') if p.id in ids),'panel.fa','fasta')==len(ids)==751
