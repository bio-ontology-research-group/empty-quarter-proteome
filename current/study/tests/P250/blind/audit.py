from collections import Counter, defaultdict
from math import comb,factorial
from pathlib import Path
import gzip,re,itertools
p=Path('../../P045')
base=Path('../../../../analysis')
orders={l.split()[0]:l.split('\t')[-1].split(';')[3] for l in (base/'sorting_draft/inputs/taxonomy_r232.tsv').read_text().splitlines()[1:]}
bad=set((base/'revision/flags/mag_exclusion_union.txt').read_text().split())
f={l.split()[1] for l in (p/'ids').read_text().splitlines()}
h={g for _,g,b,a,*_ in map(str.split,(p/'hits.tsv').read_text().splitlines()) if float(b)>=40 and int(a)>=50}
def split(s):
 pos=[i for i in range(len(s)-24) if all(s[i+j]=='C' for j in (0,3,21,24))]
 if len(pos)==1 and pos[0]+25<len(s):
  t=s[pos[0]:pos[0]+26]
  return t[1:3]+t[4:15]+t[16:21]+t[22:24], t[15]+t[25]
ref,pair=split((p/'1TJL.fa').read_text().splitlines()[1])
assert pair=='RK' and len(ref)==20
def tail(s,r=ref):
 k=sum(a==b for a,b in zip(s,r))
 if not k:return 1
 # Rook numbers for disjoint rectangular blocks of residue matches
 coef=[1]
 for aa,n in Counter(s).items():
  m=r.count(aa)
  c=[comb(n,j)*comb(m,j)*factorial(j) for j in range(min(n,m)+1)]
  new=[0]*(len(c)+len(coef)-1)
  for i,a in enumerate(coef):
   for j,b in enumerate(c):new[i+j]+=a*b
  coef=new
 return sum((-1)**(j-k)*comb(j-1,k-1)*coef[j]*factorial(len(s)-j) for j in range(k,len(coef)))/factorial(len(s))
for s in ('AAABB','BACAA','ACBBA'):
 r='BAABA'
 assert tail(s,r)==sum(sum(a==b for a,b in zip(t,r))>=sum(a==b for a,b in zip(s,r)) for t in itertools.permutations(s))/120
print(ref,tail(ref),tail(ref[::-1]))
data={}
with gzip.open(p/'members.gz','rt') as stream:
 for line in stream:
  seq=next(stream).strip()
  g=line[1:].split()[0]
  if 'partial=00;' in line and 110<=len(seq)<=190 and re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',seq) and (parts:=split(seq)):
   assert g not in data
   data[g]=len(seq),*parts
def binof(g):return g.split('::')[0]
focus=data.keys() & f
others=data.keys()-f
passing={g for g in others if tail(data[g][1])*len(others)<=.05}
print('focus, others, pass, hits, recovered, reversed',len(focus),len(others),len(passing),len(h&others),len(h&passing),sum(tail(data[g][1][::-1])*len(others)<=.05 for g in others))
edges={(binof(a),orders[binof(a)],a,b) for a in focus for b in passing-h if binof(a)==binof(b) and abs(data[a][0]-data[b][0])<=20 and binof(a) not in bad and len(orders[binof(a)])>3 and a.rsplit('_',1)[0]!=b.rsplit('_',1)[0]}
assert edges=={tuple(l.split()[:4]) for l in Path('../pairs.tsv').read_text().splitlines()} and len(edges)==40
for i in [2,3]:
 print(Counter(data[g][2] for g in {e[i] for e in edges}))
print(len({e[0] for e in edges}),Counter(e[1] for e in edges))
print('all new',Counter(data[g][2] for g in passing-h))
print('shared masked strings', len({data[e[3]][1] for e in edges} & {data[g][1] for g in h&others}))
print('focal passes',sum(tail(data[g][1])*len(others)<=.05 for g in focus))
for g in sorted(passing-h):
 if data[g][2] in ('RK','RQ'):
  print(g, data[g][0], binof(g) in bad,orders[binof(g)],[(a,data[a][0]) for a in focus if binof(a)==binof(g)])
print('original positives',Counter(data[g][2] for g in h&others))
