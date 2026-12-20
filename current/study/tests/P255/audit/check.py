from collections import Counter,defaultdict
from statistics import mean
import gzip,sys
base='../../../../analysis/sorting_draft/'
def step(g,s):
 c,i=g.rsplit('_',1)
 return f'{c}_{int(i)+s}'
def hit(s,t,x):
 return s==t and 'adh_short' in x.split(',')
assert step('x_2',1)=='x_3' and step('x_2',-1)=='x_1'
assert hit(-1,-1,'abc,adh_short') and not hit(1,-1,'adh_short') and not hit(1,1,'adh_short_2')
def mag(x):return x.split('::')[0]
D={}
for line in open('genes'):
 f,g,s=line.split()
 assert s in ['1','-'] and g not in D
 D[g]=(f,1 if s=='1' else -1)
short={l.split('\t')[9] for l in gzip.open(base+'results/shortlist/shortlist_loci_genes.tsv.gz','rt')}
R=[l.split() for l in open('../../P254/rows.tsv')][1:]
C=[l.split() for l in open('../../P254/controls.tsv')]
prior={r[3] for r in R+C}
F={mag(r[0]):r[1] for r in R if r[7:]==['test','1']}
assert len(F)==62
B=[{},{}]
for j,A in enumerate([R,C]):
 counts=Counter()
 for g,o,s,u,h,t,_,status,y in A:
  if status!='test' or mag(g) not in F:continue
  assert D[g]==(o if j else open('../../P028/panel').read().split()[2],int(s))
  assert D[u]==(h,int(t)) and u==step(g,-int(s))
  d=step(g,int(s))
  if d not in D:counts['edge']+=1
  elif g in short or d in short:counts['short']+=1
  elif d in prior:counts['prior']+=1
  else:B[j][g]=(u,g,d)
 print(j,counts,len(B[j]))
common=set(sum(B[0].values(),())) & set(sum(B[1].values(),()))
print('overlap',len(common))
for b in B:
 for g in list(b):
  if common.intersection(b[g]):del b[g]
P=set(map(mag,B[0])) & set(map(mag,B[1]))
O={F[m] for m in P}
print(len(B[0]),len(set(F[mag(g)] for g in B[0])),len(P),len(O),sum(mag(g) in P for g in B[1]),flush=True)
assert len(P)>=20 and len(O)>=10 and '' not in O
if len(sys.argv)==1:sys.exit()
want={D[d][0] for b in B for _,_,d in b.values()}
labels={}
for l in gzip.open(base+'inputs/og_annot.tsv.gz','rt'):
 f,*a=l.rstrip('\n').split('\t',6)
 if f in want:
  assert f not in labels
  labels[f]=a[4]
print('unmapped',len(want-labels.keys()))
def outcome(g):
 f,t=D[step(g,D[g][1])]
 s=D[g][1]
 x=labels.get(f,'-')
 return (int(hit(s,t,x)),int(s==t and x=='-'),s==t,x!='-',f)
for b in (B[0],[g for g in B[0] if mag(g) in P],[g for g in B[1] if mag(g) in P]):
 print(len(b),Counter(outcome(g)[:4] for g in b),Counter(outcome(g)[4] for g in b if outcome(g)[0]))
for add in (-1,1,0):
 def rate(j,m):
  return mean(outcome(g)[0]+(add==j)*outcome(g)[1] for g in B[j] if mag(g)==m)
 delta={o:mean(rate(0,m)-rate(1,m) for m in P if F[m]==o) for o in O}
 loo=[mean(d for o,d in delta.items() if o!=exclude) for exclude in O]
 print(add,mean(delta.values()),sum(v>0 for v in delta.values()),min(loo),max(loo),sorted(delta.items()))
