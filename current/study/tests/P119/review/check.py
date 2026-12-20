# Execute from tests/P119
import csv,math
from Bio.Align import substitution_matrices as sm
from collections import defaultdict, Counter
import numpy as np
S={x.splitlines()[0]:''.join(x.splitlines()[1:]) for x in open('input.fa').read().split('>')[1:]}
M=sm.load('BLOSUM62')
T={r[0]:r[1].split(' (order)')[0].split(', ')[-1] for r in csv.reader(open('../P118/proteins.tsv'),delimiter='\t') if ' (order)' in r[1]}
G={l.split()[0]:l.split('o__')[1].split(';')[0] for l in open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv') if 'o__' in l}
T.update({x:G.get(x.split('::')[0],'') for x in S if '::' in x})
E={x[1:].strip() for x in open('external.fa') if x.startswith('>')}
W={x.split()[1] for x in open('../P008/map.tsv') if x.split()[0].endswith('::38Sr1_431454_16')}
D={x.split()[0]:int(x.split()[19])-1 for x in open('PF06210.dom') if not x.startswith('#') and int(x.split()[15])<=5 and int(x.split()[16])>=95 and int(x.split()[10])==1}
B={x.split()[0]:int(x.split()[20]) for x in open('PF00027.dom') if not x.startswith('#')}
def first(keys):
 d=defaultdict(list)
 for k in keys:
  if k in D and T.get(k) and D[k]-B.get(k,0)>=44 and set(S[k][D[k]-44:D[k]-5])<=set(M.alphabet[:20]): d[T[k]].append(k)
 return sorted(map(min,d.values()))
train=first(set(B)-E-W & set(k for k in S if '::' not in k))
print(train)
def col(x,i):return S[x][D[x]+i]
pssm=[{a:sum(int(M[a,col(x,i)]) for x in train) for a in M.alphabet} for i in range(-44,-5)]
def score(s):return sum(m[a] for a,m in zip(s,pssm))/len(train)
seed=set(open('../../literature/P119/prior/seed_ids.txt').read().split())
for lab,K in [('external',E),('western',W)]:
 sel=first(K-B.keys())
 kept=train[:]
 for k in sel:
  if all(sum(col(k,i)==col(t,i) for i in range(80))<56 for t in kept): kept.append(k)
 rows=list(csv.reader(open(lab+'.tsv'),delimiter='\t'))
 assert kept[len(train):]==[r[1] for r in rows]
 assert len(set(r[2] for r in rows))==len(rows)
 wins={}
 for o,k,c,n,d,f,v,*scores in rows:
  assert T[k]==o and int(n)==D[k]
  assert f==S[k][int(n)-44:int(n)-5] and v==S[c][int(n)-44:int(n)-5]
  assert sum(abs(f.count(a)-v.count(a)) for a in M.alphabet)==int(d)
  vals=[score(x) for x in (f,f[::-1],v)]
  assert vals==list(map(float,scores))
  wins[k]=vals[0]>max(vals[1:])
 print(lab,len(K),len(sel),len(rows),sum(wins.values()),'seed overlaps',[(k,wins[k]) for k in seed & wins.keys()])
 print('positive raw scores',sum(float(r[7])>0 for r in rows))
 print('distance',np.percentile([int(r[4]) for r in rows],[0,50,100]))
rep=next(x for x in W if x.endswith('::38Sr1_431454_16'))
w=S[rep][D[rep]-44:D[rep]-5]
print('rep',D[rep],score(w),score(w[::-1]))
