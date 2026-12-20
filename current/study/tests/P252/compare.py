import gzip,sys,itertools as it,statistics as st,collections as co
from Bio.Align import PairwiseAligner
import Bio
print(sys.version,Bio.__version__)
align=PairwiseAligner(mode='global',match_score=0,mismatch_score=-1,open_gap_score=-1,extend_gap_score=-1)
def sim(a,b):return 1+align.score(a,b)/max(len(a),len(b))
def win(x):
 c,i=x.rsplit('_',1)
 return [f'{c}_{int(i)+j}' for j in range(-2,3)]
def hit(a,b):return int(bool(a&b))
def valid(x,F):return all(F.get(i) not in [None,'','NA','-'] for i in win(x))
toy=dict.fromkeys(win('a_3'),'z')
assert valid('a_3',toy) and not valid('a_4',toy) and sim('AB','A')==.5
assert hit({1},{1})-hit({1},{2})==1 and hit({1},{2})-hit({1},{1})==-1 and hit({1},{3})==0
print('toy passed')
O=dict(x.split() for x in open('bins'))
F={}
for line in open('local.tsv'):
 f,x=line.split()
 assert x not in F
 F[x]=f
M=co.defaultdict(list)
for g,x in map(str.split,open('../P045/ids')):M[g].append(x)
G={t[0]:[t[8].split(','),M[t[0]],t[7].split(',')] for t in map(str.split,open('../P251/bins.tsv')) if t[0] in O}
allx=set(it.chain.from_iterable(it.chain.from_iterable(G.values())))
S={}
with gzip.open('../P045/members.gz','rt') as h:
 for l in h:
  s=next(h).strip()
  x=l[1:].split()[0]
  if x in allx and 'partial=00' in l and set(s)<=set('ACDEFGHIKLMNPQRSTVWY'):S[x]=s
assert set(G)==set(O) and allx<=F.keys()
focal={F[x] for x in allx}
N={};E={};freq=co.Counter()
for g,o in O.items():
 xs=sum(G[g],[])
 W=sum(map(win,xs),[])
 if not S.keys()>=set(xs):print(g,'partial');continue
 if not all(valid(x,F) for x in xs):print(g,'edge',[x for x in xs if not valid(x,F)]);continue
 if len(W)!=len(set(W)):print(g,'linked');continue
 for x in xs:N[x]={F[win(x)[j]] for j in (1,3)}
 u=set.union(*(N[x] for x in xs))
 if u&focal:print(g,'focal flank');continue
 if not E:
  print('pilot',g,[(x,sorted(N[x])) for x in xs])
  if 'pilot' in sys.argv:quit()
 freq.update(u)
 E[g]=o
print('coverage',len(E),co.Counter(E.values()))
if len(set(E.values()))<5:quit()
common={k for k,v in freq.items() if v>len(E)/2}
rows=[]
for a,b in it.permutations(E,2):
 if E[a]==E[b] or a.split('__')[0]==b.split('__')[0]:continue
 def scores(x,y):
  i=(N[x]&N[y])-common
  return hit(N[x],N[y]),int(len(i)==1 and len(N[x]&N[y])<2),sim(S[x],S[y])
 def means(k):return list(map(st.mean,zip(*(scores(x,y) for x,y in it.product(G[a][0],G[b][k])))))
 rows.append([a,b,E[a],E[b],*means(1),*means(2)])
with open('pairs.tsv','w') as h:
 for r in rows:print(*r,sep='\t',file=h)
print('directed pairs',len(rows),'common',common)
def avg(v):return list(map(st.mean,zip(*v)))
def summary(drop):
 d=co.defaultdict(list)
 for a,b,o,p,*s in rows:
  if drop not in (o,p):d[o,a,p].append(s)
 for i in range(2):
  t=co.defaultdict(list)
  for k,v in d.items():t[k[:-1]].append(avg(v))
  d=t
 z={k[0]:avg(v) for k,v in d.items()}
 if not drop:print(z)
 m=avg(z.values())
 print(drop,m,[m[i]-m[3+i] for i in range(3)])
 return m
m=summary(None)
for o in sorted(set(E.values())):summary(o)
if m[0]-m[3]>=.1:print('check remaining gates')
