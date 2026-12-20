import numpy as np
for k in ('True','False'):
 x=np.loadtxt('sites'+k+'.tsv',skiprows=1)
 y=np.loadtxt('review/'+k+'.tsv')
 print(k,len(x),abs(x-y).max())
 np.testing.assert_allclose(x,y,atol=1e-10,rtol=0)
