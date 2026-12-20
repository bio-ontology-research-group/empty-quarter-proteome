from sklearn.linear_model import LogisticRegression
import runpy,numpy as np,sys
sys.path.insert(0,'../fitness')
import refit
def compare(x,y,t):
 a=refit_original(x,y,t)
 k=x.std(0)>1e-8
 mean=x.mean(0)[k];sd=x.std(0)[k]
 model=LogisticRegression(solver='lbfgs',tol=1e-10,max_iter=1500).fit((x[:,k]-mean)/sd,y)
 b=model.predict_proba((t[:,k]-mean)/sd)[:,1]
 diffs.append(abs(b-a).max())
 return a
diffs=[]
refit_original=refit.logit
refit.logit=compare
runpy.run_path('atlas.py')
print('fits, largest difference',len(diffs),max(diffs))
assert max(diffs)<0.001
