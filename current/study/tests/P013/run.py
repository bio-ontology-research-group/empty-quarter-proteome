from prepare import *
import re,sys,Bio
print(sys.version,Bio.__version__,pd.__version__,np.__version__)
def label(title):
 return bool(re.search(r'\b[35]0S ribosomal protein [ub]?[LS]\d+[a-zA-Z]?\b',title) and not re.search('transferase|modif|assembly|acetylase|kinase|protease',title.split(' [')[0],re.I))
assert label('50S ribosomal protein L34') and not label('50S ribosomal protein L34 methyltransferase') and not label('30S ribosomal subunit assembly factor')
def terms(a,b,c,d):
 n=np.maximum(1,a+b+c+d)
 return np.array([a*d/n,b*c/n])
assert np.allclose(terms(1,2,2,4),[4/9,4/9])
h=pd.read_table('hits.tsv',header=None,index_col=0,quoting=3)
assert h.index.is_unique and (h[5]<=1e-4).all()
rib=h[h[6].map(label)]
rib.to_csv('labels.tsv',sep='\t',header=False)
flag=np.isin(p,rib.index)
g=t.ct.str.split(':').str[0].to_numpy()
assert (g[p]==g[p[:,[0]]]).all()
c=np.unique(p[:,1:])
a=c[np.isin(c,rib.index)]
b=np.setdiff1d(c,a)
keep=~flag[:,1:].any(1)
print('candidate/control unique, hit, ribosomal, affected sets')
for u in (p[:,0],c):print(len(u),np.isin(u,h.index).sum(),np.isin(u,rib.index).sum())
print('sets dropped controls/either retained genomes',sum(~keep),flag.any(1).sum(),len(set(g[p[keep,0]])))
assert keep.sum()>=1800 and len(set(g[p[keep,0]]))>=80
q=np.zeros(len(t))
for rec in SeqIO.parse('both.fa','fasta'):
 s=str(rec.seq)
 q[int(rec.id)]=(s.count('K')+s.count('R')-s.count('D')-s.count('E'))/len(s)
X=np.c_[t.length,t.gc,q]
pairs=[]
for i in a:
 u=np.setdiff1d(b[g[b]==g[i]],[j for _,j in pairs])
 z=abs(X[u]-X[i])/[.25*X[i,0],.05,.05]
 ok=(z<=1+1e-10).all(1)
 if ok.any():pairs.append((i,u[ok][np.argmin(z[ok].sum(1))]))
both=np.intersect1d(g[a],g[b])
pairg=np.unique([g[i] for i,j in pairs])
print('genomes both, pairs, paired genomes',len(both),len(pairs),len(pairg))
np.savetxt('pairs.tsv',pairs,fmt='%i')
if '--audit' in sys.argv:sys.exit()
lib=pd.read_table(r/'raw/PRJEB52014.tsv')
assert len(lib)==lib.run_accession.nunique()==24
Y=np.stack([np.load(r/'raw/rna'/(k+'.npy')) for k in lib.run_accession])
def score(z):
 x,y=z.sum(-1)
 return x/y
def compare(u,v,groups,invert=False):
 def count(indices):
  return np.stack([y[:,indices[g[indices]==j]].sum(1) for j in groups],1)
 x,w=count(u),count(v)
 if v.ndim==2:w=w/v.shape[1]
 if invert:x,w=w,x
 return terms(x[:2],w[:2],x[2],w[2])
def sets(mask):
 return compare(p[mask,0],p[mask,1:],np.unique(g[p[mask,0]]))
rng=np.random.default_rng(13013)
for rep in ['CEF','C','E','F']:
 def pool(times):
  use=lib.sample_alias.str[8].isin(list(rep))&lib.sample_alias.str[9:-2].astype(float).isin(times)
  assert use.sum()==len(rep)*len(times)
  return Y[use].sum(0).astype(float)
 y=np.stack([pool([0]),pool([55]),pool([3,6,12])])
 original=score(sets(slice(None)))
 if rep=='CEF':assert np.allclose(original,[2.59495660,3.28689617])
 print(rep,'original',original,'either exclusion',score(sets(~flag.any(1))))
 results={'primary':sets(keep)}
 if len(both)>=20:results['control']=compare(a,b,both,True)
 if len(pairg)>=20:results['paired']=compare(*np.array(pairs).T,pairg,True)
 for name,z in results.items():
  print(rep,name,score(z))
  if rep=='CEF':
   n=z.shape[-1]
   if name!='paired':
    print('interval',np.quantile(score(z[:,:,rng.integers(n,size=(10000,n))]),[.00625,.99375],axis=1))
   loo=score((z.sum(-1,keepdims=True)-z)[...,None])
   print('leave one out',loo.min(1),loo.max(1),'directions',(z[0]>z[1]).sum(1),(z[0]<z[1]).sum(1))
