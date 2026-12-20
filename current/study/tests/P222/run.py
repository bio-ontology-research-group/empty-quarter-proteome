import gzip,sys,collections
from statistics import median as med
print(sys.version)
def gap(a,b):return int(b[3])-int(a[4])-1
def same(a,b,s):return a[5]==b[5]==s
a='g c 1 4 9 +'.split()
assert gap(a,'g c 2 10 18 +'.split())==0 and gap(a,'g c 2 9 17 -'.split())==-1 and not same(a,'g c 2 9 17 -'.split(),'+')
def length(a):return int(a[4])-int(a[3])+1
C={g:(o,int(f)) for g,o,h,_,f in map(str.split,open('../P221/calls')) if h=='1'}
R={g:r for g,o,r,*_ in map(str.split,open('../P221/pairs')) if g in C}
D={g:{} for g in C}
for l in gzip.open('../P221/bins.gz','rt'):
 g,c=l.split('\t',2)[:2]
 if g in R and R[g].rsplit('_',1)[0]==g+'::'+c:
  x=l.strip().split('\t')
  D[g][int(x[2])]=x
def match(g):
 d=D[g]; o,f=C[g]
 j=int(R[g].split('_')[-1]);s=d[j][5];i=j-(s=='+')
 assert d[j][6]==R[g] and same(d[i],d[i+1],s)
 assert d[2*i+1-j][14]=='TPP_enzyme_C,TPP_enzyme_M,TPP_enzyme_N'
 def ok(k):return k-1 in d and k+2 in d and k in d and k+1 in d and same(d[k],d[k+1],s) and not(length(d[k])%3 or length(d[k+1])%3)
 if not ok(i):return 'edge/frame'
 def diff(k):return sum(abs(length(d[k+p])-length(d[i+p])) for p in (0,1))
 choices=[k for k in range(i-20,i+21) if abs(k-i)>1 and ok(k) and all(x[7] not in (d[i][7],d[i+1][7]) and not x[7].endswith('::F27Dr1_263647_7') for x in (d[k],d[k+1]))]
 if not choices:return 'missing'
 k=min(choices,key=lambda k:(diff(k),abs(k-i),k))
 return [g,o,f,s,i,k,gap(d[i],d[i+1]),gap(d[k],d[k+1]),*[length(d[t]) for t in (i,i+1,k,k+1)]]
g=next(g for g in sorted(C) if isinstance(match(g),list));print(match(g))
for k in match(g)[4:6]:
 for t in (k,k+1):print(D[g][t][:8])
if len(sys.argv)==1:quit()
rows=list(map(match,sorted(C)))
print(collections.Counter(x if isinstance(x,str) else 'ok' for x in rows))
L=[x for x in rows if isinstance(x,list)]
with open('matched','w') as out:
 for x in L:print(*x,file=out)
def report(l):
 O=collections.defaultdict(list)
 for x in l:O[x[1]].append(x[7]-x[6])
 m=list(map(med,O.values()))
 r=[med(m[:j]+m[j+1:]) for j in range(len(m))]
 print(len(l),len(m),*[med(x[k] for x in l) for k in (6,7)],med(sum(O.values(),[])),med(m),min(r),max(r),sum(v>0 for v in m))
report(L)
report([x for x in L if min(x[6:8])>=0])
report([x for x in L if all(2*abs(x[k]-x[k+2])<=x[k] for k in (8,9))])
for k in (2,3):
 for t in sorted(set(x[k] for x in L)):print(t);report([x for x in L if x[k]==t])
print([sum(x[k]<0 for x in L) for k in (6,7)])
