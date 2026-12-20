from collections import defaultdict
from pathlib import Path
from statistics import median,mean
from fractions import Fraction as F
import csv,gzip,sys
print(sys.version)
base=Path(__file__).resolve().parents[1]
calls=defaultdict(list)
targets={}
tax={}
for g,o,n,f in list(csv.reader(open(base/'P053/targets'),delimiter='\t'))[1:]:
 assert n not in targets and f in ['True','False']
 targets[n]=g,f=='True'
 assert tax.setdefault(g,o)==o
for line in gzip.open(base/'P052/bins.gz','rt'):
 r=line.rstrip().split('\t')
 if r[0] in tax:calls[r[0],r[1]].append((int(r[3]),int(r[4]),r[5],r[6],r[11],r[7]))
def gap(a,b):
 return max(a[0],b[0])-min(a[1],b[1])-1
def score(x,others):
 return (mean(F((t>x)*2+(t==x),2) for t in others),F(x<=min(others),others.count(x)+1),F(1,len(others)+1))
assert gap((2,12),(11,27))==gap((11,27),(2,12))==-2
assert score(-1,[-1,-1])==(F(1,2),F(1,3),F(1,3))
assert score(1,[0])==(0,0,F(1,2))
seen=set()
groups=defaultdict(list)
families=[set(),set()]
raw=[[],[]]
for (g,c),rows in calls.items():
 rows.sort()
 for a,b in zip(rows,rows[1:]):
  if a[2]!=b[2]:continue
  y,s=(a,b) if a[2]=='+' else (b,a)
  if (y[4],s[4])!=('COG3795','COG4941'):continue
  n=s[3]
  assert n not in seen and targets[n][0]==g
  seen.add(n)
  f=targets[n][1]
  families[f].add(y[5])
  raw[f].append(gap(y,s))
  groups[g].append((f,gap(y,s)))
assert seen==targets.keys() and len(families[1])==1 and not families[1]&families[0]
assert len(groups)==len(tax)==35 and len(set(tax.values()))>=4
fold=defaultdict(list)
for g in sorted(groups):
 d=groups[g]
 x,=[v for f,v in d if f]
 z=[v for f,v in d if not f]
 sc=score(x,z)
 print(g,x,z,*sc)
 fold[tax[g]].append(sc)
 if 'pilot' in sys.argv:quit()
for d in raw:print('count median overlap',len(d),median(d),sum(v<0 for v in d))
def means(rows):return tuple(map(mean,zip(*rows)))
orders={o:means(scores) for o,scores in fold.items()}
for o,m in orders.items():print(o,len(fold[o]),*map(float,m))
allorders=means(orders.values())
print('pairwise top uniform',*map(float,allorders))
omit=[mean(m[0] for p,m in orders.items() if p!=o) for o in orders]
print('omission range',float(min(omit)),float(max(omit)),'pass',allorders[0]>=F(65,100) and min(omit)>F(1,2))
