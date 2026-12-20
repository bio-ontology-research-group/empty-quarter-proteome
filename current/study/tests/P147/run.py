import csv,gzip,sys,itertools
from collections import defaultdict,Counter
print(sys.version)
def edge(a):return min(a[1],a[2]-1-a[1])
def dist(a,b):
 if a[0]!=b[0]:return edge(a)+edge(b)+1
 d=abs(a[1]-b[1])
 return min(d,a[2]-d)
assert dist(('a',2,9),('b',2,9))==5 and dist(('a',2,9),('b',3,9))==6
assert dist(('a',0,8),('a',7,8))==1
marker=next(csv.DictReader(open('../P040/windows'),delimiter='\t'))['focal_family']
bins={r['genome']:r for r in csv.DictReader(open('../P041/counts.tsv'),delimiter='\t') if int(r['c']) and int(r['d']) and not int(r['local'])}
z=defaultdict(list)
for l in gzip.open('../P041/bins.gz','rt'):
 g,t,i,_,_,_,id,f,*_,k,p,d=l.split('\t')
 if g in bins:z[g,t].append((int(i),id,f,k.split(',')))
a=defaultdict(list)
for (g,t),v in z.items():
 for j,(_,id,f,k) in enumerate(sorted(v)):
  for ko in ['ko:K06720','ko:K10674']:
   if ko in k:a[g,ko].append((t,j,len(v),id,f))
out=[]
for g,r in bins.items():
 c=a[g,'ko:K06720']; d=a[g,'ko:K10674']
 m=[u for u in c if u[4]==marker]
 assert len(m)==int(r['c']) and len(d)==int(r['d'])
 assert all(x[0]!=y[0] or abs(x[1]-y[1])>5 for x in m for y in d)
 def score(s):return min(dist(x,y) for x in s for y in d)
 out.append((g,r['order'],int(r['pass90']),int(min(map(edge,m))>=5),score(m),score(c)))
assert len(out)==82 and sum(x[3] for x in out)==34
with open('bounds.tsv','w') as f:
 print('genome order pass90 full marker any'.replace(' ','\t'),file=f)
 for row in sorted(out):print(*row,sep='\t',file=f)
def stats(rows,j=4):
 n=sum(x[j]>5 for x in rows)
 return n,len(rows),n/len(rows)
print('marker',stats(out),'pass',stats([x for x in out if x[2]]),'any',stats(out,5))
v=[stats([x for x in out if x[1]!=o])[2] for o in set(x[1] for x in out)]
print(len(v),min(v),max(v),Counter(x[4] for x in out if x[4]<=6))
