import gzip,csv,hashlib,sys
from collections import defaultdict,Counter
print(sys.version)
a={r['gene']:r for r in csv.DictReader(open('../P145/genes.tsv'),delimiter='\t') if r['clear']=='1'}
bins={r['genome'] for r in a.values()}
z=defaultdict(list)
for l in gzip.open('../P041/bins.gz','rt'):
 g,t,i,b,e,_,id,f,*_,k,p,d=l.rstrip('\n').split('\t')
 if g in bins:z[g,t].append((int(i),id,f,int(e)-int(b)+1,k.split(','),p))
def near(v,j):
 if j>=5 and j+5<len(v):return v[j-5:j]+v[j+1:j+6]
def families(w):return {r[2] for r in w}-{'','-'}
assert near(list(range(11)),4)==None and families(near([(0,0,'a')]*11,5))=={'a'}
c=defaultdict(list)
for (g,t),v in z.items():
 v.sort()
 for j,(_,id,f,L,k,p) in enumerate(v):
  if p!='PhyH':continue
  w=near(v,j)
  if w and not any('ko:K06720' in r[4] for r in w):
   c[g].append((id,f,L,t,j,'ko:K10674' in k,w))
m=defaultdict(list)
for g,v in c.items():
 for i,f,L,t,j,b,w in v:
  if i not in a:continue
  for h,q,N,u,r,d,y in v:
   if not d and q!=f and abs(N-L)<=L/4 and (u!=t or abs(j-r)>10):
    m[a[i]['order']].append((abs(N-L)/L,i,h,w,y,f,q))
orders=sorted(m,key=lambda o:hashlib.sha256(o.encode()).digest())
print(len(orders),'orders')
pairs={}
with open('pairs.tsv','w') as out:
 for o in orders:
  gap,i,h,w,y,f,q=min(m[o])
  print(o,i,h,gap,sep='\t',file=out)
  pairs[o]=[families(v)-{f,q} for v in (w,y)]
if len(orders)<16:sys.exit()
x,y=[Counter(k for o in orders[::2] for k in pairs[o][j]) for j in (0,1)]
top=sorted(x,key=lambda k:(y[k]-x[k],k))[0]
print('discovery',len(orders[::2]),max(x.values()),top,x[top],y[top])
if x[top]<3 or x[top]-y[top]<len(orders[::2])/4:sys.exit()
print([(o,top in pairs[o][0],top in pairs[o][1]) for o in orders[1::2]])
