import sys,re,Bio
sys.path.insert(0,'../P013')
from prepare import *
print(sys.version,pd.__version__,np.__version__,Bio.__version__)
def mh(x,w):
 a,c=x[:2],x[2]
 b,d=w[:2],w[2]
 n=np.maximum(1,a+b+c+d)
 return np.array([a*d/n,b*c/n])
def ratio(z):
 a,b=z.sum(-1)
 return a/b
toy=np.array([[1.,2],[3,4],[4,6]])
assert np.allclose(ratio(mh(toy,2*toy)),1)
bad=toy.copy();bad[0]*=2
assert np.allclose(ratio(mh(bad,toy)),[2,1])
print('negative and planted change passed')
v=pd.read_table('triples.tsv')
lib=pd.read_table(r/'results/library.tsv')
assert len(lib)==lib.run_accession.nunique()==24
Y=np.stack([np.load(r/'raw/rna'/(k+'.npy')) for k in lib.run_accession])
assert np.array_equal(Y.sum(1),lib.mapped)
names=pd.read_table(r/'raw/assembly.tsv').set_index('accession').scientific_name
orig=pd.DataFrame(p[:,1:],index=p[:,0])
def calc(v,rep,label,main=False):
 def pool(times):
  use=lib.rep.isin(list(rep))&lib.time.isin(times)
  assert use.sum()==len(rep)*len(times)
  return Y[use].sum(0).astype(float)
 y=np.stack([pool([0]),pool([55]),pool([3,6,12])])
 def count(i):
  z=y[:,i]
  if z.ndim==3:z=z.mean(2)
  return pd.DataFrame(z.T,index=v.genome).groupby(level=0).sum().values.T
 A,B,D,C=map(count,[v.A.values,v.B.values,v.D.values,orig.loc[v.A].values])
 print(rep,label,len(v),A.shape[1])
 if main:print('total counts',*[q.sum(1) for q in (A,B,D)])
 for key,z in [('AB',mh(A,B)),('BD',mh(B,D)),('AC',mh(A,C))]:
  print(key,ratio(z))
  if main and key!='AC':
   up,down=(z[0]>z[1]).sum(1),(z[0]<z[1]).sum(1)
   print('up down',up,down)
   assert min(up+down)>=25
   n=z.shape[-1]
   ii=np.random.default_rng(14014).integers(n,size=(10000,n))
   print('intervals',np.quantile(ratio(z[:,:,ii]),[.00625,.99375],axis=1))
   cl=names.loc[sorted(v.genome.unique())].values
   assert not pd.isna(cl).any()
   loo=np.stack([ratio(z[:,:,cl!=k]) for k in set(cl)])
   print('omit name',len(loo),loo.min(0),loo.max(0))
calc(v,'CEF','all',True)
for k in 'CEF':calc(v,k,'all')
for k,b in v.groupby('side'):calc(b,'CEF',k)
if '--final' in sys.argv:
 def label(title):
  return bool(re.search(r'\b[35]0S ribosomal protein [ub]?[LS]\d+[a-zA-Z]?\b',title) and not re.search('transferase|modif|assembly|acetylase|kinase|protease',title.split(' [')[0],re.I))
 h=pd.read_table('final.tsv',header=None,index_col=0,quoting=3)
 assert h.index.is_unique and (h[5]<=1e-4).all()
 rib=h[h[6].map(label)]
 flags=v[['A','B','D']].isin(rib.index)
 print('hits, labelled, by arm',len(h),len(rib),flags.sum())
 calc(v[~flags.any(axis=1)],'CEF','no ribosomal')
