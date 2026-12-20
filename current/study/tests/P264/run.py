from Bio import Align,SeqIO,__version__
import csv,math,sys,statistics as st
from collections import Counter,defaultdict
from pathlib import Path
from functools import cache
print(sys.version,__version__)
al=Align.PairwiseAligner(mode='global',substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-1)
@cache
def selfscore(s):return al.score(s,s)
def sim(s,t):return al.score(s,t)/math.sqrt(selfscore(s)*selfscore(t))
def vote(a,b):return (a>b)+.5*(a==b)
p,q='WKQFIL','LIFQKW'
assert sim(p,p)==1 and vote(sim(p,p),sim(p,q))==1 and vote(sim(p,q),sim(p,p))==0 and vote(1,1)==.5
def rows(p):return csv.DictReader(open(p),delimiter='\t')
T={r['genome']:r for r in rows('../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
M,L,V=open('tests/P028/panel').read().split()
F='F31Dr2__self_SemiBin_169::F31Dr2_574798_2'
S={r.id:str(r.seq) for r in SeqIO.parse('tests/P028/q.fa','fasta')}
X={};Y={};O={};C={};P={};H={}
for r in rows('tests/P254/rows.tsv'):
 if r['status'] not in ['ranked','test'] or r['strand']!=r['orientation'] or r['family'] not in [M,F]:continue
 g=r['gene'];t=T[g.split('::')[0]];a=t['canonical_gtdb_r232_classification'].split(';')
 if min(map(len,a[2:4]))<=3:continue
 P[g],C[g],O[g]=tuple(a[:2]),tuple(a[:3]),tuple(a[:4])
 Y[g]=int(r['family']==M)
 H[g]=float(t['checkm_completeness'])>=90 and float(t['contamination'])<5
 s=S[g];X[g]=[s.count(k)/len(s) for k in 'ACDEFGHIKLMNPQRSTVWY']+[math.log(len(s))]
assert len({g.split('::')[0] for g in Y})==len(Y)
for y in [0,1]:
 G=[g for g in Y if Y[g]==y]
 print(y,len(G),len(set(map(O.get,G))),len(set(map(C.get,G))))
 assert len(set(map(O.get,G)))>=10 and len(set(map(C.get,G)))>=4
D={}
with open('tests/P264/predictions.tsv','w') as f:
 print('gene class order M14 hq alignment composition taxonomy scoreF scoreM'.replace(' ','\t'),file=f)
 for g,y in Y.items():
  train=[i for i in Y if C[i]!=C[g] and S[i]!=S[g]]
  near=[Y[i] for i in train if P[i]==P[g]] or [Y[i] for i in train]
  scores=[max(sim(S[g],S[i]) for i in train if Y[i]==k) for k in [0,1]]
  comp=[max(-math.dist(X[g],X[i]) for i in train if Y[i]==k) for k in [0,1]]
  pred=[vote(*scores[::-1]),vote(*comp[::-1]),vote(sum(near)*2,len(near))]
  D[g]=[1-abs(y-v) for v in pred]
  print(g,C[g][-1],O[g][-1],y,int(H[g]),*pred,*scores,sep='\t',file=f)
def report(G):
 R=[]
 for y in [0,1]:
  A=defaultdict(list)
  for g in G:
   if Y[g]==y:A[O[g]].append(D[g])
  R.append([st.mean(st.mean(v[j] for v in vals) for vals in A.values()) for j in range(3)])
 B=list(map(st.mean,zip(*R)))
 return [len(G),sum(D[g][0] for g in G),R[0][0],R[1][0],*B,B[0]-max(.5,*B[1:])]
print('n correct F M balanced comp tax gain')
print('all',report(Y))
print('hq',report([g for g in Y if H[g]]))
mixed={o for o in O.values() if len({Y[g] for g in Y if O[g]==o})==2}
print('mixed',len(mixed),report([g for g in Y if O[g] in mixed]))
R=[report([g for g in Y if C[g]!=c]) for c in sorted(set(C.values()))]
for f in [min,max]:print(f.__name__,list(map(f,zip(*R))))
