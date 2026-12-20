"""Resample labels within exact prevalence and phylum-spread strata."""
from pathlib import Path
import sys
dest=Path(__file__).parent
O=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else dest.resolve()
__file__=str(O/'transfer.py')
exec((O/'transfer.py').read_text().split('rows=[];sites=[];edges=[]')[0])
sel=groups['assigned']|groups['unassigned']
F=X[:,sel].tocsr()
flag=groups['unassigned'][sel]
size=np.asarray(F.sum(axis=0)).ravel().astype(int)
breadth=np.asarray(((sparse.csr_matrix(pd.get_dummies(phy,dtype=float).values).T@F)>0).sum(axis=0)).ravel()
values=[]
ref=pd.read_table(O/'sites.tsv').query("rule=='cross'")
for k,(a1,b1) in dict(RS=('RootAdjacent','Surface'),RD=('RootAdjacent','Deep'),DS=('Deep','Surface')).items():
 t,bl=contrast(a1,b1)
 D=(R@t.values.T).T
 Z=bl[:,None]!=bl
 Z=Z/Z.sum(axis=1,keepdims=True)
 W=D@F
 S=W*(Z@W)
 for ph in phy.unique():
  ix=phy.values==ph
  L=F[ix]
  j=np.flatnonzero(L.getnnz(axis=0))
  H=D[:,ix]@L[:,j]
  S[:,j]-=H*(Z@H)
 for name,mask in [('unassigned',flag),('assigned',~flag)]:
  gold=ref[(ref.group==name)&(ref.contrast==k)].set_index('site').loc[t.index].score
  np.testing.assert_allclose(S[:,mask].sum(1),gold,atol=1.e-12)
 values.append(S)
M=np.vstack(values)
rng=np.random.default_rng(20261216)
strata=pd.DataFrame(dict(n=size,p=breadth)).groupby(['n','p']).indices
fixed=[];changed=[]
for ids in strata.values():
 n=flag[ids].sum()
 if n==0:continue
 if n==len(ids):fixed.extend(ids)
 else:changed.append((ids,n))
print('fixed unassigned',len(fixed),'randomised',sum(n for _,n in changed),len(changed),flush=True)
B=M[:,fixed].sum(1)[:,None]+np.zeros((M.shape[0],1000))
for ids,n in changed:
 draw=rng.random((1000,len(ids)))
 chosen=ids[np.argpartition(draw,n,axis=1)[:,:n]]
 chosen[0]=ids[flag[ids]]
 B+=M.T[chosen].sum(1).T
np.testing.assert_allclose(B[:,0],M[:,flag].sum(1),atol=1.e-12)
out=[]
for k,vs in zip(['RS','RD','DS'],np.split(B,np.cumsum(list(map(len,values)))[:-1])):
 hits=(vs>0).sum(0)
 out.extend([k,i,z] for i,z in enumerate(hits))
 print(k,hits[0],np.percentile(hits[1:],[2.5,50,97.5]),np.mean(hits>=hits[0]))
pd.DataFrame(out,columns=['contrast','draw','correct']).to_csv(dest/'transfer_control.tsv',sep='\t',index=False)
