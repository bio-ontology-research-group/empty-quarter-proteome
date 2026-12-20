import csv,gzip,re,sys
def hits(n):return {l.split()[0] for l in open(n+'.tbl') if not l.startswith('#')}
a,b=hits('full'),hits('masked')
car=set(open('ids').read().split())
orig={l.split()[0][1:] for l in gzip.open('../P192/members.gz','rt') if l.startswith('>') and '#' in l}
def g(i):return i.split('::')[0]
orders={g(r['gene']):r['order'] for r in csv.DictReader(open('../P192/results.tsv'),delimiter='\t') if r['used']==r['pass90']=='1'}
seen=set();ok=set()
with gzip.open('members.gz','rt') as f:
 for h in f:
  assert h.startswith('>')
  i=h[1:].split()[0];s=next(f).strip().rstrip('*')
  assert i not in seen
  seen.add(i)
  if 'partial=00;' in h and re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{136,204}',s):ok.add(i)
assert orig<=seen and len(orig)==77 and set(map(g,seen))==car
print(sys.version,len(seen),len(car),len(orders),len(set(orders.values())))
for k,v in [('full',a),('masked',b),('both',a&b),('complete',a&b&ok)]:
 extra=v-orig
 pair=set(map(g,extra))&orders.keys()
 print(k,len(v),len(v&orig),len(extra),len(set(map(g,extra))),len(pair),len({orders[x] for x in pair}))
