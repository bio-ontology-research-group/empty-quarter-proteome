from context import *
from Bio import SeqIO
row=next(r for r in csv.DictReader(open(D+'submission/files/SupplementaryData3.tsv'),delimiter='\t') if r['family']==m)
assert row['context_pm2']==f'+1 SPW {len(A)/len(F):.0%}' and int(row['occurrences'])==len(F)
assert all(F[key(r)]['strand']==r['strand'] for r in A)
allgenes={r.id:r for r in SeqIO.parse(gzip.open('members.gz','rt'),'fasta') if r.seq}
for r in N:
 a=allgenes[r['gene']].description.split(' # ')
 assert (a[1],a[2],int(a[3]))==(r['start'],r['end'],1 if r['strand']=='+' else -1)
P=list(csv.DictReader(open('pairs.tsv'),delimiter='\t'))
B={r['genome']:r for r in N if r['genome'] in g}
for r in P:
 if r['ok']=='True':
  b=B[r['genome']]
  assert (r['neighbour'],r['family'])==(b['gene'],b['family'])
print('verified all next genes',len(N),'and all ok genome calls',len(g))
print('pair orders',collections.Counter(r['order'] for r in P if r['eligible']=='True'))
