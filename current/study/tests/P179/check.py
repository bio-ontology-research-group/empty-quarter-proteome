from Bio import SeqIO
from collections import defaultdict, Counter
import statistics
def lengths(path):return {s.id:len(s.seq) for s in SeqIO.parse(path,'fasta')}
r=lengths('ref.fa'); q=lengths('data.fa')
print(len(r),min(r.values()),statistics.median(r.values()),max(r.values()))
def calls(path):
 a=defaultdict(list)
 for l in open(path):
  if l.startswith('#'):continue
  t=l.split()
  if t[0] in q:a[t[0]].append(tuple(map(int,t[15:21])))
 return a
a=calls('../P061/all.dom')
assert a==calls('data.dom')
for n in range(3):
 x=[v for i,v in q.items() if len(a[i])==n]
 print(n,len(x),min(x),statistics.median(x),max(x),sum(v<min(r.values()) for v in x))
print([v for v in a.values() if len(v)==2])
import csv
rows=list(csv.DictReader(open('domains.tsv'),delimiter='\t'))
genes={x['b']:int(x['n']) for x in rows}
assert all(genes[i]==len(a[i]) for i in q)
for x in csv.DictReader(open('../P059/loci'),delimiter='\t'):
 if x['gene'] in genes:
  assert (int(x['end'])-int(x['start'])+1)==3*(q[x['gene']]+1)
print('coordinate lengths agree')
