from Bio import Align
from Bio.Align import substitution_matrices
import csv,numpy as np,itertools
from collections import Counter
m=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
def sim(a,b):
 return np.array([m.align(a,b)[0].counts().identities,(Counter(a)&Counter(b)).total()])/max(len(a),len(b))
def margin(x,y):
 a,b=x;c,d=y
 return (sim(a,c)+sim(b,d)-sim(a,d)-sim(b,c))/2
a='ACDEFGHIKLMNPQRSTVWY';b=a[::-1]
assert margin((a,b),(a,b))[0]>.5 and margin((a,b),(b,a))[0]<-.5 and np.allclose(margin((a,a),(b,a)),0) and margin((a,b),(a,b))[1]==0
print('controls pass',flush=True)
rows=list(csv.reader(open('pairs.tsv'),delimiter='\t'))
names,g=np.unique([r[0] for r in rows],return_inverse=True)
n=len(names)
assert n==12 and len(g)==51
z=np.zeros((2,len(g),len(g)))
for i,j in itertools.combinations(range(len(g)),2):
 if g[i]!=g[j]:z[:,i,j]=z[:,j,i]=margin(rows[i][-2:],rows[j][-2:])
np.save('matrix.npy',z)
W=np.eye(n)[g]/np.bincount(g)
sign=np.array(list(itertools.product([1,-1],repeat=n))).T
for M in z:
 D=M@W
 score=lambda x: (x>1e-10)+.5*(abs(x)<=1e-10)
 acc=W.T@score((D@sign)*sign[g])
 t=acc.mean(axis=0)
 print('orders',dict(zip(names,acc[:,0].tolist())))
 print('correct',score(D.sum(1)).sum(),'equal',t[0],'tail',sum(t>=t[0]-1e-10),'of',len(t))
 print('drop', [round(np.delete(W.T@score(D.sum(1)-D[:,j]),j).mean(),5) for j in range(n)])
