import numpy as np,csv,itertools
r=list(csv.reader(open('pairs.tsv'),delimiter='\t'))
o=sorted(set(x[0] for x in r))
g=np.array([o.index(x[0]) for x in r])
L=np.array([[len(x),len(y)] for *_,x,y in r]).flatten()
R=np.minimum.outer(L,L)/np.maximum.outer(L,L)
U=np.kron(np.eye(len(g)),[1,-1])
for a in [*np.load('matrix.npy'),U@R@U.T/2]:
 d=np.array([np.mean(a[:,g==k],axis=1) for k in range(len(o))])
 d[g,np.arange(len(g))]=0
 def test(sign):
  margin=np.mean(d*np.array(sign)[:,None],axis=0)*np.array(sign)[g]*12/11
  z=(margin>1e-10)+.5*(abs(margin)<=1e-10)
  return sum(z),np.mean([z[g==k].mean() for k in range(12)]),sum(abs(margin)<=1e-10)
 score=test([1]*12)
 print(score,sum(test(s)[1]>=score[1]-1e-10 for s in itertools.product([-1,1],repeat=12)))
print('shorter',sum(L[0::2]<L[1::2]))
