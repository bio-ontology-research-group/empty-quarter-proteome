"""Independent Newton fit for every quantitative contrast and organism."""
import refit,numpy as np,pandas as pd,sys
from scipy.special import expit
def newton(X,y,T):
 mean=X.mean(0);sd=X.std(0)
 sd[sd<1e-8]=1
 a=np.column_stack([np.ones(len(X)),(X-mean)/sd])
 x=np.zeros(a.shape[1]);reg=np.eye(len(x));reg[0,0]=0
 def objective(v):return np.logaddexp(0,a@v).sum()-y@(a@v)+.5*v@reg@v
 for _ in range(80):
  p=expit(a@x);w=p*(1-p)
  delta=np.linalg.solve((a.T*w)@a+reg,a.T@(p-y)+reg@x)
  if max(abs(delta))<1e-7:break
  while objective(x-delta)>objective(x)+1e-9:delta*=.5
  x-=delta
 else:raise ValueError('fit unsuccessful')
 return expit((T-mean)/sd@x[1:]+x[0])
old=refit.read(refit.here/'folds.tsv')
refit.logit=newton
def check(frame,path,*args,**kwargs):
 if path.name=='folds.tsv':
  assert frame.iloc[:,:5].equals(old.iloc[:,:5])
  for k in ['baseline','habitat','gain']:
   error=abs(frame[k]-old[k]).max()
   print(k,error,flush=True)
   assert error<1e-5
pd.DataFrame.to_csv=check
refit.main()
