import gzip,csv,collections
from Bio import SeqIO
with gzip.open('../P042/members.gz','rt') as f:raw={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(f,'fasta')}
s={}
for r in csv.DictReader(open('../P042/calls.tsv'),delimiter='\t'):
 if r['complete']=='1' and r['rev']=='0':
  i=r['id'];k=int(r['pos'].split(',')[-1])
  assert raw[i][k-1]=='C'
  s[i]=raw[i][k-5:k]
assert len(s)==131
print(collections.Counter(x[0] for x in s.values()))
assert s=={r[0]:r[3] for r in map(str.split,open('calls.tsv'))}
