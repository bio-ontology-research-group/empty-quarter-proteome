# Run from tests/P110/review with python3 check.py
import csv,gzip,sys
from collections import defaultdict, Counter
print(sys.version)
B='F38Dr3__single_SemiBin_96::F38Dr3_87927_42'
C='48Sr2__self_SemiBin_567::48Sr2_1756395_2'
D=set(open('../../P109/retained').read().split())
meta={r['']:r for r in csv.DictReader(open('../../P108/bins.tsv'),delimiter='\t')}
def rows():
 with gzip.open('../../P108/bins.gz','rt') as f:
  for line in f: yield line.rstrip('\n').split('\t')
def ko(r,k): return 'ko:K'+k in r[13].split(',')
S={r[0] for r in rows() if r[7]==C and ko(r,'06720')}
def orders(s): return {meta[g]['order'] for g in s}-{''}
for s,n,o in [(S&D,20,5),(S-D,10,3)]:
 print(len(s),orders(s))
 assert len(s)>=n and len(orders(s))>=o
print('shared',orders(S&D)&orders(S-D))
bins=defaultdict(list)
for r in rows():
 if r[0] in S: bins[r[0]].append(r)
def run(triplet):
 return len(set((x[1],x[5]) for x in triplet))==1 and all(int(y[2])-int(x[2])=={'+':1,'-':-1}[x[5]] for x,y in zip(triplet,triplet[1:]))
assert run([['','a',i,0,0,'-'] for i in [3,2,1]])
assert not run([['','a',i,0,0,'+'] for i in [1,2,4]])
res={}
for g,rr in bins.items():
 b=[r for r in rr if r[7]==B]
 c=[r for r in rr if r[7]==C]
 a=[r for r in rr if ko(r,'06718')]
 unique=len(b)==len(c)==sum(ko(r,'06720') for r in rr)==1
 valid=unique and ko(b[0],'00836')
 abc=valid and any(run([x,b[0],c[0]]) for x in a)
 bac=valid and any(run([b[0],x,c[0]]) for x in a)
 exact=abc and any(run([x,b[0],c[0]]) and [x[13],b[0][13],c[0][13]]==['ko:K06718','ko:K00836','ko:K06720'] for x in a)
 flank=unique and set(range(int(c[0][2])-2,int(c[0][2])+3))<={int(x[2]) for x in rr if x[1]==c[0][1]}
 res[g]=(unique,valid,abc,bac,exact,flank,flank and abc)
print('n unique valid abc bac exact full abc_full')
for s in (S&D,S-D,S,{g for g in S if meta[g]['quality']=='True'}):
 print(len(s),*map(sum,zip(*(res[g] for g in s))))
 for o in sorted(orders(s)|{''}):
  other=[g for g in s if meta[g]['order']!=o]
  print('omit',o or '?',sum(res[g][2] for g in other),len(other))
