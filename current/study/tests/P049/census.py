from collections import Counter,defaultdict
import csv,gzip
from pathlib import Path
src=Path('../../../analysis/sorting_draft')
O='F27Dr1__single_SemiBin_111::F27Dr1_263647_7'
R='F33PRr1__single_SemiBin_10::F33PRr1_1456961_16'
T={l.split()[0]:l.split(';')[3][3:] for l in list(open(src/'inputs/taxonomy_r232.tsv'))[1:]}
def relation(r,o):
 t,i,s=r;u,j,z=o
 if t!=u:return 'apart'
 if abs(j-i)>1:return 'gap'
 assert j!=i
 if s!=z:return 'opposed'
 return 'ordered' if j-i==step[s] else 'reverse'
step={'+':1,'-':-1}
a=('t',2,'-')
assert [relation(a,b) for b in [('t',1,'-'),('t',3,'-'),('t',1,'+'),('u',1,'-'),('t',4,'-')]]==['ordered','reverse','opposed','apart','gap']
seen=set()
L={f:defaultdict(dict) for f in [R,O]}
with gzip.open(src/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as h:
 next(h)
 for line in h:
  if not line.startswith((O,R)):continue
  f,g,t,i,d,j,start,end,s,name,fam,*_=line.split('\t')
  if d=='0':
   assert i==j and fam==f and name not in L[f][g]
   L[f][g][name]=(t,int(i),s)
   if len(L[R])+len(L[O])==1:print(line.strip())
  elif abs(int(d))==1:
   assert int(j)==int(i)+int(d)
   seen.add((g,t,int(j)))
orders=sorted(set(T[g] for g in L[R])-{''})
C=defaultdict(Counter)
G=sorted(L[R].keys() & L[O].keys())
assert len(G)==408
def visible(g,x,d):
 t,i,s=x
 return (g,t,i+d*step[s]) in seen
rows=[]
for g in G:
 r,o=L[R][g],L[O][g]
 typ=min((relation(x,y) for x in r.values() for y in o.values()),key=['ordered','reverse','opposed','gap','apart'].index)
 single=len(r)==len(o)==1
 use=single and visible(g,next(iter(r.values())),1) and visible(g,next(iter(o.values())),-1)
 if use and T[g]:C[T[g]][typ=='ordered']+=1
 rows.append((g,T[g],len(r),len(o),typ,int(use)))
print('named orders',len(orders))
for h in (0,1):
 q=orders[h::2]
 print(h,sum((C[t] for t in q),Counter()),[(t,C[t]) for t in q if min(C[t][True],C[t][False])>=3])
if any(sum(min(C[t][True],C[t][False])>=3 for t in orders[h::2])<4 for h in (0,1)):
 print('stop')
 for v in (True,False):print('single',v,Counter(t for _,_,r,o,t,_ in rows if (r==o==1)==v))
 print('observable',Counter(t for *_,t,u in rows if u))
 with open('counts.tsv','w') as f:csv.writer(f,delimiter='\t').writerows([('genome','order','R','O','arrangement','eligible'),*rows])
