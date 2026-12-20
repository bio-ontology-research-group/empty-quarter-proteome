from pathlib import Path
import numpy as np,pandas as pd,sys,itertools
d=Path(__file__).resolve().parent
root=d.parents[1]
sys.path.insert(0,str(root/'revision/resampling'))
import check_transect_resampling as h
h.WORK=h.load_model()
_,_,_,km,mat,_,ref,stable=h.WORK
out=[]
for omit in [(),*((i,) for i in range(6)),*itertools.combinations(range(6),2)]:
 keep=~np.isin(np.arange(len(km))//10,omit)
 m=mat[keep]
 with np.errstate(divide='ignore',invalid='ignore'):
  pref=(m*km.to_numpy()[keep,None]).sum(0)/m.sum(0)
 pref=np.array([float(f'{v:.6g}') for v in pref])
 both,t,n,lam=h.fit(pref,(m>0).sum(0)>=10)
 for i in stable:
  out.append([str(omit),keep.sum(),n,lam,ref.index[i],t[i],i in both and t[i]*ref.t_km.iloc[i]>0])
 print(omit,n,lam,sum(x[-1] for x in out[-len(stable):]),flush=True)
pd.DataFrame(out,columns=['omitted','sites','species','lambda','family','screen_t','passes']).to_csv(d/'omit.tsv',sep='\t',index=False)
