from Bio import Align
from Bio.Align import substitution_matrices
import csv,statistics
a=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
def align(x,y):
 u,v=[s.replace('C','X') for s in (x,y)]
 h=a.align(u,v)[0]
 ij=[(i,j) for i,j in h.indices.T if i>=0 and j>=0]
 left=ij[0][1];right=ij[-1][1]+1
 ident=sum(u[i]==v[j]!='X' for i,j in ij)/len(ij)
 cov=len(ij)/len(x)
 rev=a.score(u,v[::-1])
 return dict(left=left,tail=len(y)-right,coverage=cov,identity=ident,score=h.score,rev=rev,ok=int(ident>=.3 and cov>=.8 and h.score>rev),total=y.count('C'),inside=y[left:right].count('C'))
toy='MNWVRTYCTIFEVVKGL'
assert align(toy,'CCC'+toy+'CC')['inside']==1
R={(r['g'],r['f']):r['seq'] for r in csv.DictReader(open('calls.tsv'),delimiter='\t') if r['primary']=='1'}
D=[dict(genome=g,**align(x,R[g,'M30'])) for (g,f),x in R.items() if f=='M14' and (g,'M30') in R]
with open('span.tsv','w') as file:
 w=csv.DictWriter(file,list(D[0]),delimiter='\t');w.writeheader();w.writerows(D)
A=[r for r in D if r['ok']]
print(len(D),len(A))
for k in A[0]:
 if k!='genome':
  z=[r[k] for r in A];print(k,min(z),statistics.median(z),max(z))
print('both >50, >=4 total, >=4 inside',sum(min(r['left'],r['tail'])>50 for r in A),sum(r['total']>=4 for r in A),sum(r['inside']>=4 for r in A))
