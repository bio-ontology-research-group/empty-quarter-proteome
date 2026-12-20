"""Refit only the pair comparison, requiring identical traits and planted truth."""
import numpy as np,pandas as pd,hashlib,tempfile,os
from pathlib import Path
from shared_run import PairModel,simulate,initialise,rpm,ROOT,rule_stats
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
out=ROOT/'results'
def process(spec):
 n,h,r=spec
 p,truth=simulate(P,Xp,trees,n,h,r)
 d=out/f'n{n:03}_h{h:.2f}_s{r:02}'
 buf=p.to_csv(sep='\t',float_format='%.17g')
 assert hashlib.sha256(buf.encode()).hexdigest()==(d/'simulated_preference.sha256').read_text().strip(),d
 from io import StringIO
 p=pd.read_table(StringIO(buf),index_col=0)
 calls=pd.read_table(d/'calls.tsv')
 diag=pd.read_table(d/'diagnostics.tsv',float_precision='round_trip')
 t=pd.read_table(d/'truth.tsv')
 for k,m in models.items():
  ii,e=truth[k];test=t[t.contrast==k]
  assert test.family.tolist()==names[ii].tolist() and np.array_equal(test.effect.values,e)
  idx,s=m.fit(p)
  col=rpm.VARS[k][0]
  ok=np.isfinite(p[col].reindex(T.index))
  stats=rule_stats(k,'matched_pairs',idx,s,ii,dict(zip(ii,np.sign(e))),ii,X,ok)
  for key in ['calls','true','wrong_sign','false','false_carrier_overlap']:
   calls.loc[(calls.contrast==k)&(calls.rule=='matched_pairs'),key]=stats[key]
  diag.loc[diag.contrast==k,['pair_tested','pair_planted_tested']]=[len(m.valid),np.isin(ii,m.valid).sum()]
  pd.DataFrame({'og':names[idx],'sign':s.astype(int)}).to_csv(d/f'matched_pairs_{k}.tsv',sep='\t',index=False)
 calls.to_csv(d/'calls.tsv',sep='\t',index=False)
 diag.to_csv(d/'diagnostics.tsv',sep='\t',index=False)
 return spec
if __name__=='__main__':
 with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR') or Path.home()/'tmp') as td:
  cohort,_=initialise(Path(td))
  T,P,X,names,mi,trees=rpm.load_inputs(cohort)
 T['size']=np.log10(T.size_bp/(T.completeness/100))
 names=np.array(names)
 Xp=X[[mi[x] for x in P.index]]
 models={k:PairModel(T,P,X,mi,trees,k) for k in rpm.VARS}
 jobs=list(pd.read_table(ROOT/'grid.tsv',header=None).itertuples(index=False,name=None))
 with ProcessPoolExecutor(4,mp_context=mp.get_context('fork')) as pool:
  for i,spec in enumerate(pool.map(process,jobs),1):
   if i%20==0:print(i,spec,flush=True)
