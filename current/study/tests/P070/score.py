from choose import *
from statistics import mean
def near(p,j,targets):
 return any((p,j+i) in targets for i in range(-5,6) if i)
assert near('a',1,{('a',6)}) and not near('a',1,{('a',7),('b',2),('a',1)})
def loc(s):
 p,j=s.strip().rsplit('_',1)
 return p,int(j)
pos=set(map(loc,gzip.open(D/'positions.gz','rt')))
hits=defaultdict(list)
targets=set()
for line in open(D/'hits'):
 k,g=line.split()
 p,j=loc(g)
 assert (p,j) in pos
 hits[k].append((p,j))
 if k in N and not p.startswith('V42PRr2__single_SemiBin_33::'):targets.add((p,j))
bad='V42PRr2__single_SemiBin_33'
print('positive control',sum(near(p,j,targets) for p,j in targets),len(targets))
for k in sorted(A):
 assert {p.split('::')[0] for p,j in hits[k]}==C[k]
 full=defaultdict(list)
 raw=set()
 for p,j in hits[k]:
  g=p.split('::')[0]
  if g==bad or g not in U or O[g] in ('','o__'):continue
  t=near(p,j,targets)
  if t:raw.add(g)
  if all((p,j+i) in pos for i in range(-5,6)):full[g].append(t)
 grouped=defaultdict(list)
 for g,v in full.items():grouped[O[g]].append(any(v))
 a=[mean(grouped[o]) for o in sorted(grouped)]
 print(k,len((C[k]&U)-{bad}),len(raw),len(full),sum(map(any,full.values())),len(a),mean(a[::2]),mean(a[1::2]),min(mean(a[:i]+a[i+1:]) for i in range(len(a))),max(mean(a[:i]+a[i+1:]) for i in range(len(a))))
