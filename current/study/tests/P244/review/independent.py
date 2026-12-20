import csv,gzip,sys,scipy, numpy as np
from itertools import combinations
from collections import defaultdict, Counter
from scipy.optimize import milp,LinearConstraint
def rows(file):
 return list(csv.DictReader(open(file+'.tsv'),delimiter='\t'))
def solve(edges):
 if not edges:return 0
 nodes=sorted(set().union(*edges))
 mat=[[int(n in e) for e in edges] for n in nodes]
 r=milp(-np.ones(len(edges)),integrality=1,constraints=LinearConstraint(mat,0,1))
 assert r.success
 return round(-r.fun)
def edges(records):
 return {(a,b) for (a,x),(b,y) in combinations(sorted(records),2) if a!=b and x==y}
assert solve(edges([('1','ab'),('2','ab')]))==1
assert solve(edges([('1','ab'),('2','ba')]))==0
print(sys.version,scipy.__version__,np.__version__)
panel=rows('../../P243/panel')
hits={r[0] for s in ('train','test') for l in open('../../P243/'+s+'.dom') if not l.startswith('#') for r in [l.split()] if int(r[16])+1-int(r[15])>=64}
p={r['gene']:r for r in panel if r['near'] in hits}
assert len(p)==len(hits)
u={r['focal'] for r in rows('../../P242/union') if r['hit']=='True'}
print('hits, bins, orders, P242 overlap, unique to P242',len(p),len({r['genome'] for r in p.values()}),len({r['order'] for r in p.values()}),len(u&p.keys()),len(u-p.keys()))
f={}
bg=defaultdict(set)
for l in gzip.open('../../P241/candidates.gz','rt'):
 g,h,a,b=l.split()[:4]
 bg[g.split('::')[0]].add((a,b))
 if g in p:
  assert h==p[g]['near'] and g not in f
  f[g]=(a,b)
assert f.keys()==p.keys()
E=edges([(p[g]['order'],f[g]) for g in p])
print('all families, edges, matching',len(set(f.values())),len(E),solve(E))
print(sorted(Counter(f.values()).values(),reverse=True))
if solve(E)>=10:
 C=set()
 for g,h in combinations(p,2):
  a,b=sorted((p[g]['order'],p[h]['order']))
  if a==b or f[g]!=f[h]:continue
  if any(set(z).isdisjoint(f[g]) for z in bg[p[g]['genome']] & bg[p[h]['genome']]): C.add((a,b))
 print('relaxed controls',len(C),solve(C))
sys.path.insert(0,'../../P241')
from domains import profiles
d=profiles('../../P241/pool')[0]
print('omitted from new panel',[(g,g in d) for g in sorted(u-p.keys())])
print('added by copy count',Counter(p[g]['copies'] for g in sorted(p.keys()-u)))
