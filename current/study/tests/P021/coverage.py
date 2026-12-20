import gzip,collections
hits=set(open('cog.ids').read().split())
maps=collections.defaultdict(set)
for l in open('loci.tsv'):
 x=l.split()
 maps[x[5]].add(x[3])
tax={a[3:]:b.split(';')[3] for a,b in (l.split('\t') for l in gzip.open('taxonomy.gz','rt'))}
orders=collections.Counter()
for h in hits:
 if len(maps[h])==1:
  orders[tax.get(next(iter(maps[h])),'unknown')]+=1
print(len(hits),len(maps),len(orders.keys()-{'unknown'}),orders)
