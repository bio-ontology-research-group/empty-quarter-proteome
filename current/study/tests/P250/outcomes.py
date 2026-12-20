import gzip,re,statistics as st
from math import comb
from collections import defaultdict,Counter
rows=[x.split() for x in open('pairs.tsv')]
assert len(set(x[0] for x in rows))>=12 and len(set(x[1] for x in rows))>=6
ids={g for x in rows for g in x[2:4]}
p={}
with gzip.open('../P045/members.gz','rt') as h:
 for l in h:
  s=next(h).strip()
  g=l[1:].split()[0]
  if g in ids:
   p[g]=''.join(re.search('C..C.{11}(.).{5}C..C(.)',s).groups())
for i in [2,3]:print(Counter(p[g] for g in set(x[i] for x in rows)))
bins=defaultdict(lambda:[set(),set()])
for b,o,a,c,*_ in rows:
 bins[o,b][0].add(a)
 bins[o,b][1].add(c)
def rate(gs):return st.mean(p[g] in ['RK','RQ'] for g in gs)
orders=defaultdict(list)
for (o,b),(a,c) in bins.items():orders[o].append(rate(c)-rate(a))
scores=[]
for o,l in sorted(orders.items()):
 print(o,len(l),st.mean(l))
 scores.append(st.mean(l))
n=sum(x!=0 for x in scores)
k=sum(x>0 for x in scores)
print('avg range sign p',st.mean(scores),min(scores),max(scores),k,n,sum(comb(n,j) for j in range(k,n+1))/2**n)
print('omission',[(sum(scores)-x)/(len(scores)-1) for x in [max(scores),min(scores)]])
