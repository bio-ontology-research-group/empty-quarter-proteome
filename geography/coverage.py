"""Report denominator and carrier coverage before applying training selection."""
import engine as e
import pandas as pd,numpy as np
e.inputs()
rows=[]
for r in e.regions:
 for side in ['train','test']:
  w=e.partition(r,side)
  for k in e.keys:
   raw=e.raw(w,k)
   p=e.prefs(raw,k)
   ok=p[k+'_all_n'].values>=10
   f=pd.read_table(e.out/f'{r}-{side}-{k}-base.tsv.gz',index_col=0)
   assert f.index.equals(e.ids) and (f.species==ok.sum()).all()
   n=np.asarray(e.X[ok].sum(0)).ravel()
   enough=(n>=5)&(ok.sum()-n>=5)
   rows.append([r,side,k,len(w),w.site.nunique(),len(raw[0]),sum(ok),e.T[ok].stratum.nunique(),sum(enough),f.testable.sum(),(f.hit!=0).sum()])
pd.DataFrame(rows,columns='region side key libraries sites paired_or_position species strata five_each testable hits'.split()).to_csv('coverage.tsv',sep='\t',index=False)
