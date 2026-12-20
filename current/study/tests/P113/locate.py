from collections import defaultdict, Counter
import csv
def rows(f):return csv.DictReader(open(f+'.tsv'),delimiter='\t')
M={r['g']:r for r in rows('../P027/calls') if r['primary']=='1' and r['f']=='M30'}
hits=defaultdict(list)
for l in open('../P028/domains'):
 if l.startswith('#'):continue
 a=l.split()
 if a[0][:2] in ('N_','C_','L_'):hits[a[0][2:]].append((a[0][0],int(a[2]),*map(int,a[17:21])))
R=[]
for r in rows('../P027/span'):
 if r['ok']!='1':continue
 g=r['genome'];s=M[g]['seq'];L=len(s);x=int(r['left']);y=L-int(r['tail'])
 C={i for i,c in enumerate(s,1) if c=='C'}
 seg=set(range(x+1,y+1))
 assert len(C&seg)==int(r['inside'])<4 and len(C)==int(r['total'])
 A=set();E=set();B=set()
 for side,n,a,b,p,q in hits[g]:
  assert n==dict(N=x,C=L-y,L=L)[side]
  offset=y if side=='C' else 0
  env=set(range(p+offset,q+1+offset))
  assert not env&seg
  if side=='L':
   A.update(range(a,b+1));E.update(env)
  B.update(env)
 assert A<=E<=B
 R.append([g,M[g]['order'],len(C),len(C&seg),int(bool(A)),int(bool(B)),*[len(C&(seg|z)) for z in (A,E,B)]])
assert len(R)==26
with open('counts.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow('genome order total segment intact any aligned envelope broad'.split());w.writerows(R)
D=[r for r in R if r[2]>=4]
assert len(D)==20
for i in [6,7,8]:
 O=sorted(set(r[1] for r in D))
 print(i,'detected, reaches four',Counter((r[4 if i<8 else 5],r[i]>=4) for r in D))
 print('by order',Counter((r[1],r[i]>=4) for r in D))
 v=[sum(r[i]>=4 for r in D if r[1]!=o)/sum(r[1]!=o for r in D) for o in O]
 print('deletion',min(v),max(v))
with open('spwcounts.tex','w') as f:
 for name,i in [('spwaligned',6),('spwbroad',8)]:
  print(r'\expandafter\def\csname Result@'+name+r'\endcsname{'+str(sum(r[i]>=4 for r in D))+'}',file=f)
