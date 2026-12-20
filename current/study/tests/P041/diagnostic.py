import gzip,collections,csv
a=collections.defaultdict(list)
m=open('../P040/windows').readlines()[1].split()[0]
for l in gzip.open('bins.gz','rt'):
 r=l.split('\t')
 a[r[0],r[1]].append((int(r[2]),r[7],r[13].split(',')))
local=set();other=set();same=set()
for (g,ct),v in a.items():
 v.sort()
 for i,(_,f,k) in enumerate(v):
  if 'ko:K10674' in k:
   if any('ko:K06720' in h and fam==m for _,fam,h in v):same.add(g)
   for _,fam,h in v[max(0,i-5):i+6]:
    if 'ko:K06720' in h:(local if fam==m else other).add(g)
assert local==set(open('nearD').read().split())
rows=list(csv.DictReader(open('counts.tsv'),delimiter='\t'))
for complete in (False,True):
 b={r['genome'] for r in rows if int(r['c']) and not int(r['local']) and (not complete or int(r['full']))}
 u=b&set(open('joint').read().split())
 print(len(b),len(u),len(u&other),len(u&same))
 print(sorted(u&other))
