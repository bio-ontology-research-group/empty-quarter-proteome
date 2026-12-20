from match import *
from statistics import mean
P='TPP_enzyme_C,TPP_enzyme_M,TPP_enzyme_N'
def hit(s,w):
 a,p=w[-1 if s=='+' else 1]
 return int(s==a and p==P)
for s in '+-':
 t='+-'.replace(s,'')
 assert hit(s,{-1:(s,P),1:(t,P)})==(s=='+')
 assert not hit(s,{-1:(s,P+',x'),1:(s,'-')})
D=[l.split() for l in open('pairs')]
assert len(D)>=40 and len(set(r[1] for r in D))>=10
ids={i for r in D for i in r[2:4]}
A={};B={};F=set()
for l in gzip.open('bins.gz','rt'):
 x=l.rstrip().split('\t')
 if x[7].endswith('::F27Dr1_263647_7'):F.add(x[0])
 if x[6] in ids:A[x[6]]=x
 if x[14]==P:B[key(x)]=x[5],x[14]
def score(i):
 x=A[i]
 return hit(x[5],{d:B.get(key(x,d),('','')) for d in (-1,1)})
O=c.defaultdict(list); C=c.Counter()
with open('calls','w') as f:
 for g,o,r,b,*_ in D:
  i,j=score(r),score(b)
  C[g in F,i,j]+=1; O[o].append(i-j)
  print(g,o,i,j,int(g in F),file=f)
print(C)
for l in [list(sum(O.values(),[])),[mean(v) for v in O.values()]]:
 print(len(l),mean(l))
for fn in [lambda a:mean(sum(a,[])),lambda a:mean(map(mean,a))]:
 l=[fn([v for k,v in O.items() if k!=h]) for h in O]
 print(min(l),max(l))
