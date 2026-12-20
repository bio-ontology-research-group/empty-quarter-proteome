import csv
from Bio import SeqIO
from collections import Counter
seq={r.id:str(r.seq) for r in SeqIO.parse('targets.fa','fasta')}
ind={r['id']:r for r in csv.DictReader(open('check/sites.tsv'),delimiter='\t')}
calls=Counter()
for r in csv.DictReader(open('sites.tsv'),delimiter='\t'):
 k=r['id']
 if k not in ind:continue
 a=ind[k]
 if a['index']:assert seq[k][int(a['index'])-1]==a['residue']
 if r['local']=='0' or r['local']!=r['global']:continue
 i=int(r['local'])
 assert seq[k][i-4:i+3]==r['flank']
 same=a['index']==str(i)
 if r['role']=='control':
  assert same and r['site']==dict(I='C',II='G')[r['type']]
 else:print(k,i,r['site'],a['index'],a['residue'])
 calls[r['role'],same]+=1
assert calls=={('control',True):32,('large',True):2,('large',False):10}
print(calls)
