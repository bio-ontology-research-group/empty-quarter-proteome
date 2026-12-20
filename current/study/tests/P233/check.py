import gzip,collections,csv
from Bio import SeqIO
from fractions import Fraction
def read(n):return list(csv.DictReader(open(n+'.tsv'),delimiter='\t'))
raw={x.id:str(x.seq) for x in SeqIO.parse(gzip.open('../P046/members.gz','rt'),'fasta') if 'partial=00' in x.description}
a={x.id:str(x.seq).upper() for x in SeqIO.parse('../P046/all.aln','fasta')}
groups=collections.defaultdict(list)
for b,g in map(str.split,open('../P046/ids')):groups[b].append(g)
for u in read('eligible'):
 assert set(groups[u['bin']])=={u['a'],u['b']}
 for g in groups[u['bin']]:assert a[g].replace('-','')==raw[g]
hits=collections.defaultdict(set)
for u in read('pairs'):
 w,v,p,q,r,s=map(Fraction,[u[k] for k in 'w v aa ab ba bb'.split()])
 h=sorted([w,v,p,q,r,s],reverse=True)
 ok=h[1]>h[2] and max(w,v)<h[1] and min(max(p,q),max(r,s),max(p,r),max(q,s))>=h[1]
 assert str(ok)==u['hit']
 if ok:hits[u['query']].add(u['order'])
for u in read('queries'):assert len(hits[u['bin']])==int(u['matches'])
print(len(read('pairs')),sum(len(x)>=2 for x in hits.values()),len(hits))
