import csv,itertools
def rows(p):
 return [l.split() for l in open(p)]
def passes(r):return int(r[6])-int(r[7])>=100 and float(r[9])<=1e-5
assert not passes('a b 1 101 1 99 101 2 80 1e-8'.split())
o={r['mag']:r['order'] for r in csv.DictReader(open('../P198/species.tsv'),delimiter='\t')}
def order(k):return o[k.split('::')[0]]
ids={l[1:].strip() for l in open('tails.fa') if l.startswith('>') and not l.startswith('>rev')}
p=[r for r in rows('pair') if r[0] in ids and passes(r)]
pairs=set(itertools.product(ids,repeat=2))
assert len(p)==9 and {(r[0],r[1]) for r in p}==pairs
for r in p:
 if order(r[0])!=order(r[1]):print(r[0],r[1],int(r[6])-int(r[7]),r[8])
for f in ['hits','replay']:
 h=[r for r in rows(f) if not r[0].startswith('pre')]
 assert len(h)==9 and {(r[0],r[1]) for r in h if passes(r)}==pairs
 print(f,len(h),'self panel only')
assert ids<={r[1] for r in rows('hits') if r[0].startswith('pre')}
c={k:int(n) for k,n,_ in rows('../P198/coverage.tsv') if k in o}
assert sum(c.values())==611283
b={order(k) for k in ids}
print(len(c),len(set(o.values())),b)
print('inside',sum(n for k,n in c.items() if o[k] in b),'outside',sum(n for k,n in c.items() if o[k] not in b))
