from pathlib import Path
from collections import defaultdict, Counter
import gzip,sys
def binid(x):return x.split('::')[0]
def group(ids):
 d=defaultdict(set)
 for x in ids:d[binid(x)].add(x)
 return d
def separate(a,b):return any(x.rsplit('_',1)[0]!=y.rsplit('_',1)[0] for x in a for y in b)
a=group(['x::a_1']*2);b=group(['y::a_1'])
assert len(a['x'])==1 and not a.keys()&b.keys()
b=group(['x::a_2'])
assert a.keys()&b.keys()=={'x'} and not separate(a['x'],b['x']) and separate(a['x'],{'x::b_2'})
print(sys.version,'pilot passed')
src=Path('../../../analysis')
bad=set((src/'revision/flags/mag_exclusion_union.txt').read_text().split())
tax={g:(float(c),float(d),t.split(';')[3],t.split(';')[1]) for g,c,d,t in [x.strip().split('\t') for x in (src/'sorting_draft/inputs/taxonomy_r232.tsv').read_text().splitlines()[1:]]}
f=group(x.split()[1] for x in open('../P045/ids'))
r=[x.split() for x in open('../P250/masked.tsv')]
assert all(x[-1]=='0' for x in r)
old={x[0] for x in r if x[2]=='old'}
new={x[0] for x in r if x[2]=='new' and x[6]=='1'}
assert len(old)==34 and len(new)==51 and not old&new
A,B=map(group,(old,new))
U=A.keys()|B.keys()
assert U<=f.keys()
seq={}
with gzip.open('../P045/members.gz','rt') as h:
 for line in h:
  s=next(h).strip()
  x=line[1:].split()[0]
  if x in old|new:seq[x]=s
assert len(seq)==85
Q={g for g in U-bad if len(tax[g][2])>3}
H={g for g in Q if tax[g][0]>=90 and tax[g][1]<=5}
with open('bins.tsv','w') as o:
 for g in sorted(U):print(g,*tax[g],int(g in Q),int(g in H),','.join(sorted(A.get(g,[]))),','.join(sorted(B.get(g,[]))),sep='\t',file=o)
for name,S in [('all',U),('clean',Q),('strict',H)]:
 D=A.keys()&B.keys()&S
 L={g for g in D if separate(A[g],B[g])}
 if name=='strict':D=L
 print(name,len(A.keys()&S),len(B.keys()&S),len(D),len(L),len({g.split('__')[0] for g in D}))
 for ids in old,new:print('unique sequences',len({seq[x] for x in ids if binid(x) in S}),len({seq[x] for x in ids if binid(x) in D}))
 orders={tax[g][2] for g in S}
 counts=[sum(tax[g][2]==t for g in D) for t in orders]
 print('orders',len(orders),sum(x>0 for x in counts),'range',min(counts),max(counts),'omit',len(D)-max(counts),len(D)-min(counts))
 if name=='clean':
  for i in [2,3]:
   p,q=[Counter(tax[g][i] for g in S&k.keys()) for k in (A,B)]
   print(len(p),len(q),sorted(p.keys()&q.keys()),sorted(p.items()),sorted(q.items()))
