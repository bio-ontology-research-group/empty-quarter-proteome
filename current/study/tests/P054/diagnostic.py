from match import *
A=pd.read_table('../P052/bins.gz',header=None,usecols=[0,1,2,11],keep_default_na=False).set_index([0,1,2])[11].to_dict()
def side(i,j,k):
 l,r=A[P[i][k]],A[P[j][k]]
 if not (l.startswith('COG') and r.startswith('COG')):return np.nan
 return int(l==r)
for i,j in [('x','y'),('u','v')]:
 for k in (1,2):z[i+str(k)]=[side(l,r,k) for l,r in zip(z[i],z[j])]
 w=z[[i+'1',i+'2']]
 print(i,w.count().tolist(),w.sum().tolist(),len(w.dropna()),w.dropna().prod(axis=1).sum())
print('complete',len(z.dropna()),z.dropna().iloc[:,-4:].sum())
z.to_csv('cog.csv',index=False)
