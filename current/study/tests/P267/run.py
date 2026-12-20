from Bio import Align,SeqIO,__version__
import csv,math,sys,statistics as st
from collections import defaultdict
from functools import cache
print(sys.version,__version__)
def rows(p):return csv.DictReader(open(p),delimiter='\t')
T={r['genome']:r for r in rows('../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
def genome(i):return i.split('::')[0]
def cl(i):return T[genome(i)]['canonical_gtdb_r232_classification'].split(';')[2]
S={r.id:str(r.seq) for k in (258,260) for r in SeqIO.parse(f'tests/P{k}/panel.fa','fasta') if not r.id.startswith('rev')}
F=open('tests/P028/panel').read().split()[2]
C={i:f for i,f,*_ in map(str.split,open('tests/P254/controls.tsv'))}
R={r['neighbor']:r['family'] for r in rows('tests/P260/calls.tsv') if r['pair']=='1'}
A=list(rows('tests/P258/calls.tsv'))
D={genome(r['gene']):r for r in A if r['group']=='rows' and r['pair']=='1' and r['family']=='F31Dr2__self_SemiBin_169::F31Dr2_574798_2'}
pairs=[]
for r in A:
 j=r['gene'];g=genome(j)
 if r['strict']!='1' or g not in D:continue
 assert r['vkor']=='0'
 i=D[g]['gene']
 ref=[k for k in R if R[k] not in (F,C[j]) and len(cl(i))>3 and len(cl(k))>3 and cl(k)!=cl(i) and S[k] not in (S[i],S[j])]
 if len(set(map(R.get,ref)))<3:print('loss',i,j);continue
 pairs.append((D[g]['order'],g,i,j,ref))
print(len(D),len(R),len(pairs),len({p[1] for p in pairs}),len({p[0] for p in pairs}),flush=True)
assert len({p[1] for p in pairs})>=20 and len({p[0] for p in pairs})>=10
al=Align.PairwiseAligner(mode='global',substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-1)
def comp(s):return [s.count(k)/len(s) for k in 'ACDEFGHIKLMNPQRSTVWY']+[math.log(len(s))]
@cache
def score(s,t):
 n=math.sqrt(al.score(s,s)*al.score(t,t))
 return al.score(s,t)/n,-math.dist(comp(s),comp(t)),al.score(s,t[::-1])/n
def win(x,y):return int(x>y)+.5*(x==y)
a='WGRPATL'
assert score(a,a)==(1,0,score(a,a[::-1])[0]) and score(a,a)[2]<1 and win(0,0)==.5
def best(i,L):return list(map(max,zip(*(score(S[i],S[k]) for k in L))))
def report(drop=None,hq=False,out=None):
 Z=defaultdict(lambda:defaultdict(list))
 for o,g,i,j,L in pairs:
  if o==drop or hq and (float(T[g]['checkm_completeness'])<90 or float(T[g]['contamination'])>=5):continue
  L=[k for k in L if R[k]!=drop]
  x,y=best(i,L),best(j,L)
  v=list(map(win,x,y));Z[o][g].append(v)
  if out:print(o,i,j,len(L),*x,*y,*v,sep='\t',file=out)
 def avg(l):return list(map(st.mean,zip(*l)))
 b=avg([avg([avg(l) for l in z.values()]) for z in Z.values()])
 return [len(Z),sum(map(len,Z.values())),*b,b[0]-max(.5,*b[1:])]
with open('tests/P267/scores.tsv','w') as f:
 print('order focal control refs f_align f_comp f_reverse c_align c_comp c_reverse align comp reverse'.replace(' ','\t'),file=f)
 print('all',report(out=f))
print('hq',report(hq=True))
for ds in [{p[0] for p in pairs},set(R.values())]:
 z=[report(d) for d in sorted(ds)]
 print(len(z),list(map(min,zip(*z))),list(map(max,zip(*z))))
