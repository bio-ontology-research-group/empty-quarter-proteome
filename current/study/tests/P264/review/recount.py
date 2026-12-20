import csv,math,sys,gzip
from Bio import SeqIO,Align, __version__
from collections import Counter
import statistics as st
from Bio.Align import substitution_matrices
print(sys.version,__version__)
M,_,V=open('tests/P028/panel').read().split()
F='F31Dr2__self_SemiBin_169::F31Dr2_574798_2'
tax={g:(t.split(';')[1:4],float(c)>=90 and float(x)<5) for g,c,x,t in list(csv.reader(open('../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t'))[1:]}
seq={r.id:str(r.seq) for r in SeqIO.parse('tests/P028/q.fa','fasta')}
A=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-1)
def credit(a,b):return .5 if a==b else int(a>b)
assert A.score('AA','A')==-6 and A.score('ACD','ACD')==19 and [credit(1,2),credit(2,1),credit(1,1)]==[0,1,.5]
R={}
for r in csv.DictReader(open('tests/P254/rows.tsv'),delimiter='\t'):
 if r['status'] not in ['ranked','test'] or r['family'] not in [M,F] or r['strand']!=r['orientation']:continue
 g=r['gene'];(p,c,o),h=tax[g.split('::')[0]]
 if min(len(c),len(o))<=3:continue
 assert r['order']==o[3:]
 u,i=g.rsplit('_',1);assert r['upstream']==u+'_'+str(int(i)-int(r['strand']))
 R[g]=(r['family']==M,p,c,o,h)
Y=[True,False]
for y in Y:
 q=[r for r in R.values() if r[0]==y]
 print(y,len(q),len(set(r[2] for r in q)),len(set(r[3] for r in q)))
 assert len(set(r[2] for r in q))>=4 and len(set(r[3] for r in q))>=10
D={g:A.score(seq[g],seq[g]) for g in R}
X={g:[seq[g].count(a)/len(seq[g]) for a in 'ACDEFGHIKLMNPQRSTVWY']+[math.log(len(seq[g]))] for g in R}
res={}
for g,(y,p,c,o,h) in R.items():
 pool=[k for k in R if R[k][2]!=c and seq[k]!=seq[g]]
 near=[k for k in pool if R[k][1]==p] or pool
 scores=[]
 for label in [y,not y]:
  keys=[k for k in pool if R[k][0]==label]
  scores.append((max(A.score(seq[k],seq[g])/math.sqrt(D[g]*D[k]) for k in keys),-min(math.dist(X[k],X[g]) for k in keys),sum(R[k][0]==label for k in near)))
 res[g]=[credit(a,b) for a,b in zip(*scores)]
def summary(sub):
 orders=[{R[g][3] for g in sub if R[g][0]==y} for y in Y]
 out=[]
 for j in range(3):
  rates=[st.mean(st.mean(res[g][j] for g in sub if R[g][0]==y and R[g][3]==o) for o in l) for y,l in zip(Y,orders)]
  out += [st.mean(rates)]+rates
 return out+[out[0]-max(.5,out[3],out[6])]
mixed={r[3] for r in R.values() if r[0]}&{r[3] for r in R.values() if not r[0]}
for sub in [R,[g for g in R if R[g][-1]],[g for g in R if R[g][3] in mixed]]:
 print(len(sub),len(set(R[g][3] for g in sub)),[Counter(res[g][0] for g in sub if R[g][0]==y) for y in Y],summary(sub))
print([(min(a),max(a)) for a in zip(*(summary([g for g in R if R[g][2]!=c]) for c in set(r[2] for r in R.values())))])
