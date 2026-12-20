from pathlib import Path
import numpy as np,pandas as pd,sys
d=Path(__file__).resolve().parent
sys.path.insert(0,str(d.parent/'batch'))
import refit as f
v,a,n,e=f.load()
w=v[v.batch_status=='complete']
runs=sorted(w.run_number.unique())
print(w.groupby('run_number').size())
assert len(w)==508 and len(runs)==4
rows=[]
for pair in f.PAIRS:
 log=[]
 _,allv=f.comparison_sites(w,a,pair,True,log)
 print(pair[0],len(allv),len(log),len({(r['site'],r['visit']) for r in log}))
 for r in runs[1:]:
  left=w.run_number.isin([runs[0],r])
  scores=[]
  for h in (w[left],w[~left]):
   _,y=f.comparison_sites(h,a,pair,True)
   scores.append(np.where(np.isfinite(y).sum(0)>=5,f.average_finite(y),np.nan))
  keep=np.isfinite(scores).all(axis=0)&~np.isin(n,list(e))
  corr=np.corrcoef(np.array(scores)[:,keep])[0,1] if keep.sum()>1 else np.nan
  rows.append([pair[0],runs[0],r,keep.sum(),corr])
o=pd.DataFrame(rows,columns=['contrast','first_run','second_run','species','pearson'])
print(o);o.to_csv(d/'split.tsv',sep='\t',index=False)
