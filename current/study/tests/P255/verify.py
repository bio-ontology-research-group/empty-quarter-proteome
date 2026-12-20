import csv
from fractions import Fraction as Q
from collections import defaultdict, Counter
from statistics import mean
d={k:(f,'1' if b=='1' else '-1') for k,f,b in map(str.split,open('raw'))}
L=dict(map(str.split,open('anno')))
X=defaultdict(list)
Z=defaultdict(list)
for a,t,g,o,s,p,h,f,b,r in csv.reader(open('flanks.tsv'),delimiter='\t'):
 if r!='ok':continue
 assert d[h]==(f,b)
 assert int(h.split('_')[-1])-int(p.split('_')[-1])==2*int(s)
 label=L.get(f,'-')
 v=int(s==b and ',adh_short,' in ','+label+',')
 z=int(s==b and label=='-')
 X[a,o].append((t,v,z))
 Z[t].append(v)
assert len(Z['F'])==38 and sum(Z['F'])==4
P={k:x for k,x in X.items() if {a for a,*_ in x}=={'C','F'}}
assert len(P)==21
for t,n,z in [('F',21,3),('C',36,8)]:
 a=[(v,u) for x in P.values() for k,v,u in x if k==t]
 assert len(a)==n and sum(v for v,u in a)==2 and sum(u for v,u in a)==z
for m in ('','F','C'):
 W=defaultdict(list)
 for (g,o),x in P.items():
  def rate(k):return mean(Q(v+(m==k)*z) for t,v,z in x if t==k)
  W[o].append(rate('F')-rate('C'))
 T={o:mean(x) for o,x in W.items()}
 print(m,mean(T.values()),{k:v for k,v in T.items() if v})
 assert len(T)==12 and sum(v>0 for v in T.values())==(4 if m=='F' else 1)
 if not m:assert mean(T.values())==Q(1,18)
