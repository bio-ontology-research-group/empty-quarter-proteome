import re,gzip,sys,itertools
from collections import Counter
from math import comb,factorial
from fractions import Fraction
from pathlib import Path
src=Path('../P045')
def core(s):
 a=list(re.finditer('(?=C..C.{17}C..C)',s))
 if len(a)==1 and len(s)>a[0].start()+25:
  t=s[a[0].start():]
  return t[1:3]+t[4:15]+t[16:21]+t[22:24]
def matches(a,b):
 return sum(i==j for i,j in zip(a,b,strict=True))
def tail(a,b):
 # Count placements of k labelled matches within disjoint amino-acid blocks.
 n=len(a)
 m=matches(a,b)
 if not m:return Fraction(1)
 poly=[1]
 for c,x in Counter(a).items():
  y=b.count(c)
  d=min(x,y)
  out=[0]*(len(poly)+d)
  for j in range(d+1):
   for i,z in enumerate(poly):
    out[i+j]+=z*comb(x,j)*comb(y,j)*factorial(j)
  poly=out
 return Fraction(sum((-1)**(k-m)*comb(k-1,m-1)*p*factorial(n-k) for k,p in enumerate(poly) if k>=m),factorial(n))
ref=(src/'1TJL.fa').read_text().splitlines()[1]
r=core(ref)
assert len(r)==20 and core(ref[:128]+'A'+ref[129:138]+'A'+ref[139:])==r
assert tail(r,r)<1e-8 and tail(r,r[::-1])>.05
for t in set(itertools.permutations('AACDE')):
 assert tail('AAACD',''.join(t))==Fraction(sum(matches('AAACD',p)>=matches('AAACD',t) for p in itertools.permutations(t)),120)
print(sys.version,'toy OK',r,tail(r,r),tail(r,r[::-1]))
if 'pilot' in sys.argv:quit()
f={x.split()[1] for x in open(src/'ids')}
hit={g for _,g,c,l,*_ in map(str.split,open(src/'hits.tsv')) if float(c)>=40 and int(l)>=50}
data={}
with gzip.open(src/'members.gz','rt') as h:
 for line in h:
  s=next(h).strip()
  if not 110<=len(s)<=190 or 'partial=00' not in line or set(s)-set('ACDEFGHIKLMNPQRSTVWY'):continue
  t=core(s)
  if t:
   g=line[1:].split()[0]
   assert g not in data
   data[g]=(len(s),t)
n=len(data.keys()-f)
print('focal nonfocal',len(data)-n,n)
with open('masked.tsv','w') as o:
 for g,(l,t) in data.items():
  p,q=tail(r,t),tail(r,t[::-1])
  print(g,l,'focal' if g in f else 'old' if g in hit else 'new',t,matches(r,t),float(p),int(p*20*n<=1),int(q*20*n<=1),sep='\t',file=o)
