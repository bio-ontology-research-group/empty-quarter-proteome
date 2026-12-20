import csv,statistics as st
from fractions import Fraction as F
def hits(f):
 return {w[0] for l in open(f+'.dom') if l[0]!='#' for w in [l.split()] if int(w[16])-int(w[15])+1>=64}
r=hits('train')
q=hits('test')
assert r==hits('review/single') and q==hits('review/multiple')
data=list(csv.DictReader(open('results.tsv'),delimiter='\t'))
ind={i:j for i,*j in map(str.split,open('review/nearest.tsv'))}
near={d['gene']:d['near'] for d in csv.DictReader(open('panel.tsv'),delimiter='\t')}
assert len(data)==len(ind)==111
for d in data:
 assert ind[d['gene']]==[d[k] for k in 'sct']
 assert str(d['near'] in q)==d['hit']
def measure(k,omit=None):
 rows=[d for d in data if d['order']!=omit]
 def weight(d):
  group=[x for x in rows if x['hit']==d['hit']]
  o=[x for x in group if x['order']==d['order']]
  return F(1,2*len({x['order'] for x in group})*len({x['bin'] for x in o})*sum(x['bin']==d['bin'] for x in o))
 return sum(weight(d) for d in rows if (near[d[k]] in r)==(d['near'] in q))
s,c,t=map(measure,'sct')
print(s,c,t,s-c)
assert s>=F(7,10) and 0<s-c<F(1,10) and c>t>F(1,2)
g=[measure('s',o)-max(measure('c',o),measure('t',o),F(1,2)) for o in {x['order'] for x in data}]
print(float(min(g)),float(max(g)))
