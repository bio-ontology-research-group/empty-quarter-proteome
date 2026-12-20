import pandas as pd,numpy as np
from pathlib import Path
p=Path('tests/P132')
for k,n,m,b in [('original',235,2416,-.257220693),('batch',201,1930,-.270331100)]:
 z=pd.read_table(p/(k+'.tsv'),index_col=0)
 c=pd.read_table('tests/P131/results.tsv')
 v=c[(c.copies==1)&c.aa.isin(['V','I'])]
 assert set(v.genome)&set(z.index)==set(z[z.group=='selected'].index)
 z=z[z.group.isin(['selected','absent'])]
 X=np.column_stack([pd.get_dummies(z.family),z['size'],z.contamination,z.completeness,z.x])
 y=z.RD_all
 assert z.x.sum()==n and len(z)==m+n
 fit=np.linalg.lstsq(X,y,rcond=None)[0][-1]
 print(k,n,m,fit)
 assert abs(fit-b)<1e-8 and abs(-fit-b)>0.1
