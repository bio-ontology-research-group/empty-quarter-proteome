import gzip,sys
from statistics import median
from collections import Counter
print(sys.version)
src="../../P221/"
selected={g:(o,f) for g,o,a,b,f in map(str.split,open(src+'calls')) if a=='1'}
assert len(selected)==193
targets={r.rsplit('_',1)[0]:(g,int(r.rsplit('_',1)[1])) for g,o,r,*_ in map(str.split,open(src+'pairs')) if g in selected}
contigs={c:{} for c in targets}
for line in gzip.open(src+'bins.gz','rb'):
 g,c,i,a,b,s,r,f,*etc=line.rstrip(b'\n').split(b'\t')
 prefix=r.decode().rsplit('_',1)[0]
 if prefix in targets:
  assert r==g+b'::'+c+b'_'+i and int(i) not in contigs[prefix]
  contigs[prefix][int(i)]=(int(a),int(b),s.decode(),f.decode(),etc[6].decode())
def calc(a,b,s):
 if a[2]!=s or b[2]!=s:return
 x=a[1]-a[0]+1
 y=b[1]-b[0]+1
 if x%3 or y%3:return
 return b[0]-a[1]-1,x,y
assert calc((1,9,'+'),(10,18,'+'),'+')==(0,9,9)
assert calc((1,9,'-'),(9,17,'-'),'-')==(-1,9,9)
assert calc((1,9,'-'),(9,17,'+'),'-') is None
D=[]
missing=Counter()
with open('pairs.tsv','w') as fout:
 for c,(g,r) in targets.items():
  A=contigs[c]
  o,f=selected[g]
  s=A[r][2]
  k=r-1 if s=='+' else r+1
  assert A[k][4]=='TPP_enzyme_C,TPP_enzyme_M,TPP_enzyme_N'
  assert A[k][3] not in ('','-')
  j=min(k,r)
  windows={i:calc(A[i],A[i+1],s) for i in A if {i-1,i+1,i+2}<=A.keys()}
  if not windows.get(j):
   missing['edge']+=1
   continue
  t,x,y=windows[j]
  choices=[]
  for i,w in windows.items():
   if not w or not 2<=abs(i-j)<=20:continue
   if any(A[u][3] in (A[r][3],A[k][3]) or A[u][3].endswith('::F27Dr1_263647_7') for u in (i,i+1)):continue
   z,p,q=w
   choices.append((abs(x-p)+abs(y-q),abs(i-j),i,z,p,q))
  if not choices:
   missing['comparison']+=1
   continue
  _,_,i,z,p,q=min(choices)
  if not D:print('pilot',c,j,i,A[j],A[j+1],A[i],A[i+1],t,z)
  print(g,o,j,i,t,z,x,y,p,q,sep='\t',file=fout)
  D.append((o,z-t,min(t,z)>=0,2*abs(p-x)<=x and 2*abs(q-y)<=y,s,f,t,z))
print(missing)
for name,data in [('all',D),('nonoverlap',[r for r in D if r[2]]),('length',[r for r in D if r[3]]),('plus',[r for r in D if r[4]=='+']),('minus',[r for r in D if r[4]=='-']),('withoutF',[r for r in D if r[5]=='0'])]:
 orders={r[0] for r in data}
 vals=[median(r[1] for r in data if r[0]==o) for o in orders]
 deletion=[median(vals[:i]+vals[i+1:]) for i in range(len(vals))]
 print(name,len(data),len(vals),'target/control/difference genome medians',*[median(r[i] for r in data) for i in [6,7,1]],'order summary',median(vals),min(deletion),max(deletion),'positive orders',sum(v>0 for v in vals))
