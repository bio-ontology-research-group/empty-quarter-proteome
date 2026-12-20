from census import *
from itertools import combinations,product
from statistics import mean
w={(r['genome'],r['contig'],r['focal_index']):r['strand'] for r in csv.DictReader(open('../P040/windows'),delimiter='\t') if r['offset']=='0'}
a=collections.defaultdict(dict)
for line in open('ask'):
 f=line.rstrip().split('\t')
 g,c,i=f[:3]
 if g not in m:continue
 r=v[g]; l=(int(f[4])-int(f[3])+1)/3
 assert l.is_integer()
 if 300<=l<=550 and 'AA_kinase' in f[14].split(',') and 'Homoserine' not in f[14] and 'Homoserine' not in f[10]:
  a[g][int(not local(r,c,i))]=(f[7],l,f[5]==w[g,r['contig'],r['idx']],f[6])
b={g:[a[g][k][0] for k in range(2)] for g in m if len(a[g])==2 and max(a[g][k][1] for k in range(2))<=1.2*min(a[g][k][1] for k in range(2))}
o={g:v[g]['order'] for g in b}
print(len(b),collections.Counter(o.values()))
assert len(b)>=12 and len(set(o.values()))>=6
with open('pairs.tsv','w') as out:
 for g in b: print(g,o[g],v[g]['pass90'],*a[g][0],*a[g][1],sep='\t',file=out)
def score(gs,diff=False,swaps=False):
 t=collections.defaultdict(list)
 for g in gs:t[o[g]].append(g)
 p=[]
 for i,j in combinations(sorted(t),2):
  z=[(g,h) for g,h in product(t[i],t[j]) if not diff or g.split('__')[0]!=h.split('__')[0]]
  if z:p.append((i,j,[mean(b[g][u]==b[h][k] for g,h in z) for u,k in product(range(2),repeat=2)]))
 if not p:return
 q=[mean(x[k] for i,j,x in p) for k in range(4)]
 print(len(gs),len(t),len(p),q,q[0]-q[3])
 if swaps:
  assert len(t)<=16
  vals=[]
  for s in product(range(2),repeat=len(t)):
   d=dict(zip(sorted(t),s))
   vals.append(mean(x[2*d[i]+d[j]]-x[3-2*d[i]-d[j]] for i,j,x in p))
  print(sum(x>=vals[0]-1e-10 for x in vals),len(vals))
  for h in sorted(t):
   print(h,mean(x[0]-x[3] for i,j,x in p if h not in (i,j)))
score(b,swaps=True)
score(b,True)
score([g for g in b if v[g]['pass90']=='1'])
score([g for g in b if a[g][0][2]])
for k in range(2): print(collections.Counter(x[k] for x in b.values()))
mode=collections.Counter(x[0] for x in b.values()).most_common()[0][0]
score([g for g in b if b[g][0]!=mode])
