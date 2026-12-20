import gzip,csv,collections,re
from Bio import SeqIO
rows=list(csv.reader(open('../P158/data.tsv'),delimiter='\t'))
fam=collections.Counter(r[1] for r in rows).most_common()[0][0]
markers=collections.Counter(r['genome'] for r in csv.DictReader(open('../P020/calls.tsv'),delimiter='\t'))
by=collections.defaultdict(list)
with gzip.open('../P158/members.gz','rt') as f:
 for r in SeqIO.parse(f,'fasta'):
  if '#' not in r.description:group=r.id;continue
  if group!=fam:continue
  g=r.id.split('::')[0]
  _,l,h,strand,a=r.description.split(' # ')
  seq=str(r.seq)
  ok='partial=00' in a and int(h)-int(l)+1==3*(len(seq)+1) and not set(seq)-set('ACDEFGHIKLMNPQRSTVWY')
  by[g].append((r.id,ok,seq,l,h))
pairs=[]
counts=collections.Counter()
for gene,f,o,prod,ko,l,h in rows:
 if f!=fam:continue
 g=gene.split('::')[0]
 copies=by[g]
 x,=[r for r in copies if r[0]==gene]
 assert x[3:]==(l,h)
 if markers[g]!=1:counts['multiple markers']+=1;continue
 if len(copies)!=2:counts[len(copies)]+=1;continue
 if not all(r[1] for r in copies):counts['partial']+=1;continue
 y,=[r for r in copies if r!=x]
 pairs.append((o,x[0],y[0],x[2],y[2]))
print(counts,len(pairs),collections.Counter(r[0] for r in pairs))
csv.writer(open('pairs.tsv','w'),delimiter='\t').writerows(sorted(pairs))
