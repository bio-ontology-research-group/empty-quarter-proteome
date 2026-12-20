import csv,collections,gzip
from Bio import SeqIO
d=list(csv.DictReader(open('train'),delimiter='\t'))
s={i.id:str(i.seq) for i in SeqIO.parse(gzip.open('panel.gz','rt'),'fasta')}
assert len(s)==847 and set(s)==set(open('ids').read().split())
for l in ['True','False']:
 g=[r for r in d if r['label']==l]
 print(l,len(g),sum(float(r['cov'])>=.8 and float(r['identity'])>=.25 for r in g),sum(r['pattern']=='C'*8 for r in g))
print(collections.Counter((r['order'],r['label']) for r in d if float(r['identity'])>=.25 and float(r['cov'])>=.8))
