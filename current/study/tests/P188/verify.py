import csv,collections
from Bio import AlignIO
def rows(f):return list(csv.reader(open(f),delimiter='\t'))
p=rows('pairs.tsv')
review=[x.split() for x in open('review/counts') if '::' in x]
assert sorted([x[:2]+x[3:4]+x[-2:] for x in p])==sorted([x[:3]+x[-2:] for x in review])
a=AlignIO.read('../P182/hit.afa','fasta')
aa={r.id:[c for c in r.seq if c.isupper() or c=='-'][76] for r in a}
for x,y,g,o,u,v,i,j in p:assert (aa[x],aa[y])==(i,j)
groups=collections.defaultdict(set)
for x,y,g,*_ in p:groups[g].update([x,y])
print(collections.Counter((len(s),sum(aa[i]=='C' for i in s)) for s in groups.values()))
ctx=dict(rows('contexts.tsv'))
q=rows('../P182/pairs.tsv')[1:]
assert len(q)==16 and all(ctx[i]=='iso' for r in q for i in r[:2])
print('32 isolated')
