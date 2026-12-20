from pathlib import Path
import pandas as pd,numpy as np
from types import SimpleNamespace
root=Path('../analysis/sorting_draft')
a=SimpleNamespace(d=root/'inputs',stratum='genus')
src=(root/'habitat_markers.py').read_text()
exec(src[src.index('T = pd.read_csv'):src.index('rows, cols, ogs')])
x=pd.read_table('tests/P105/model.tsv',index_col=0)
x['stratum']=T.stratum
y=x[['x','completeness','contamination','size','km_all']]
z=(y-y.groupby(x.stratum).transform('mean')).values
u,v=z[:,:4],z[:,4]
b=np.linalg.lstsq(u,v,rcond=None)[0]
t=b[0]/np.sqrt(np.linalg.inv(u.T@u)[0,0]*sum((v-u@b)**2)/(len(x)-x.stratum.nunique()-4))
print(b[0],t)
assert round(t,3)==7.107
