import engine as e
import pandas as pd,numpy as np
from pathlib import Path
e.inputs()
h=pd.read_table(e.rev/'habitat_tests_by_family.tsv.gz',index_col='family',low_memory=False)
for k in e.keys:
 raw=e.raw(e.D,k)
 p=e.prefs(raw,k)
 # A duplicate draw changes weight without changing distinct-site eligibility.
 draw=np.repeat(raw[0],2)
 d=e.prefs(raw,k,draw,True)
 np.testing.assert_allclose(d,p,equal_nan=True)
 d=e.prefs(raw,k,draw,False)
 assert np.array_equal(d[k+'_all_n'],2*p[k+'_all_n'])
 P=e.st.P.reindex(e.T.index)
 cols=k+'_all_n'+('site' if k=='km' else '')
 keep=P.index.isin(e.excluded)==False
 np.testing.assert_allclose(P.loc[keep,cols],p.loc[keep,cols])
 if k=="km":keep &= p[cols].values>0  # archive stores zero for absent species
 np.testing.assert_allclose(P.loc[keep,k+'_all'],p.loc[keep,k+'_all'],equal_nan=True,rtol=5e-4,atol=5e-7)
 if k=="km":P["km_all_n"]=P[cols]
 y=e.two(P,k,True)
 ref=h.loc[e.ids]
 both=ref['two_test_candidate_'+k]
 print(k,len(y),sum(y.both!=0),both.sum(),sum((y.both!=0)!=both),flush=True)
 assert ((y.both!=0)==both).all()
 print('baseline passed',k,flush=True)
