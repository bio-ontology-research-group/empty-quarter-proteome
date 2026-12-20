"""One joint prediction. Run with manifest.tsv abundance.tsv as arguments."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t,nct
base=Path(__file__).resolve().parents[1]/'current/study/source-data'
labels=['D','C','L-D/2','C/2-L']
def check(ok,why):
 if not ok: raise ValueError(why)
def catalogue():
 s=pd.read_table(base/'species.tsv.gz',index_col='mag')
 L=s.L; D=L+s.other+s.Donly; C=L+s.other+s.Conly
 check(s.index.is_unique and (len(s),D.sum(),C.sum(),L.sum(),s.flag.sum())==(5437,47,159,27,387),'catalogue')
 return pd.DataFrame(dict(D=D,C=C,L=L,flag=s.flag))
def power():
 sd=pd.read_table(base/'site-differences.tsv')[['D','C','marginD','marginC']].std().values
 p=nct.sf(t.ppf(.95,89),89,np.array([.8,3,.4,.7])*np.sqrt(90/.625)/sd)
 return sd,p,max(0,1-sum(1-p))
def analyse(m,a):
 s=catalogue()
 cols='block site library compartment day batch reason'.split()
 check(set(m)==set(cols) and len(m)==432 and not m.isna().any().any(),'manifest schema')
 check(m.map(lambda v:isinstance(v,str) and bool(v.strip()) and v==v.strip()).all().all(),'empty field')
 check(m.library.is_unique and m.block.nunique()==108 and m.site.nunique()==216,'identifiers')
 check(m.groupby('block').size().eq(4).all() and m.groupby('site').block.nunique().eq(1).all(),'nesting')
 check(set(m.compartment)=={'deep','root'} and not m.duplicated(['site','compartment']).any(),'pair')
 ok=m.reason.eq('pass')
 check(m.loc[ok,['day','batch']].ne('-').all().all(),'missing metadata')
 same=m.groupby('site')[['day','batch']].transform('nunique').eq(1).all(axis=1)
 check(a.index.is_unique and a.columns.is_unique and set(a.columns)==set(s.index) and set(a.index)==set(m.library[ok]),'matrix labels')
 x=a.loc[m.library[ok],s.index].to_numpy(float)
 check(np.isfinite(x).all() and (x>=0).all() and np.isfinite(x.sum(1)).all(),'values')
 positive=pd.Series(False,index=m.index);positive.loc[ok]=x.sum(1)>0
 keep=(positive&same).groupby(m.block).transform('all')
 blocks=sorted(m.block[keep].unique())
 result={'complete':blocks,'excluded':sorted(set(m.block)-set(blocks)),'decision':'inconclusive'}
 if len(blocks)<2:return result
 rows=m.loc[keep].set_index('library')
 x=a.loc[rows.index,s.index].to_numpy(float)
 x=x/x.sum(1)[:,None]*100
 for label,mask in [('primary',np.ones(len(s))),('unflagged',(~s.flag).to_numpy())]:
  dif=pd.DataFrame(x@(s[['D','C','L']].values*mask[:,None]),index=rows.index,columns=['D','C','L'])
  b=dif.mul(rows.compartment.map({'deep':1,'root':-1}),axis=0).groupby(rows.block).sum()/2
  b['L-D/2']=b.L-b.D/2;b['C/2-L']=b.C/2-b.L
  low=b.mean()-t.ppf(.95,len(b)-1)*b.sem()
  result[label]=pd.DataFrame(dict(mean=b.mean(),lower=low))
  if label=='primary' and len(b)>=90:
   result['decision']='supported' if (low[labels]>0).all() and (b[labels].std()>0).all() else 'not established'
 return result
if __name__=='__main__':
 print('Planning SD, marginal powers, joint lower bound',power())
 if len(sys.argv)>1:
  m=pd.read_table(sys.argv[1],dtype=str,keep_default_na=False)
  a=pd.read_table(sys.argv[2],index_col=0,dtype=str,keep_default_na=False)
  for key,val in analyse(m,a).items():print(key,val)
