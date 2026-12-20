import gzip,csv,sys,collections,statistics
def gaps(q):
 return [int(b[3])-int(a[4])-1 for a,b in zip(q,q[1:])]
def adjusted(x,y,z):return y-(x+z)/2
for s in ('+','-'):
 q=[[0,0,i,10*i,10*i+5,s] for i in range(4)]
 assert gaps(q)==[4]*3 and adjusted(*gaps(q))==0
 q[2][3]=14
 assert gaps(q)==[4,-2,4] and adjusted(*gaps(q))==-6
print(sys.version)
w={(r[0],r[1],int(r[2])):r for r in csv.reader(gzip.open('../P058/window.gz','rt'),delimiter='\t',quoting=3)}
groups=collections.defaultdict(lambda:[[],[]])
seen=set()
for o,g,a,b,p,u,L,h in csv.reader(open('../P270/data.tsv'),delimiter='\t'):
 assert g not in seen
 seen.add(g)
 c,i=a.split('::')[1].rsplit('_',1)
 d=1 if w[g,c,int(i)][5]=='+' else -1
 q=[w[g,c,int(i)+d*j] for j in (-1,0,1,2)]
 assert [r[6] for r in q[1:3]]==[a,b]
 if any((int(r[4])-int(r[3])+1)%3 for r in q):continue
 if 'pilot' in sys.argv:
  print([r[:6] for r in q],gaps(q[::d]),h);quit()
 key=o,''.join('S' if r[5]==q[1][5] else 'O' for r in q[::3])
 groups[key][int(u)].append((g,q,d,int(h)))
t={k:v for k,v in groups.items() if all(v)}
n=len(set(o for o,s in t))
counts=[sum(len(v[j]) for v in t.values()) for j in (0,1)]
print(len(seen),sum(len(x)+len(y) for x,y in groups.values()),len(t),n,counts)
with open('matched.tsv','w') as f:
 for (o,s),v in sorted(t.items()):
  for u,A in enumerate(v):
   for g,*_ in A: print(g,o,s,u,sep='\t',file=f)
if n<10 or min(counts)<20:print('STOP');quit()
M=statistics.median
def value(r,adj):
 g,q,d,h=r
 a,b,c=gaps(q[::d])
 assert b==h
 return adjusted(a,b,c) if adj else b
for adj in (False,True):
 by=collections.defaultdict(list)
 for (o,s),(x,y) in sorted(t.items()):
  by[o].append(M(value(r,adj) for r in x)-M(value(r,adj) for r in y))
 z=list(map(M,by.values()))
 print(adj,dict(zip(by,z)))
 loo=[M(z[:i]+z[i+1:]) for i in range(n)]
 print(M(z),sum(i>0 for i in z),min(loo),max(loo))
