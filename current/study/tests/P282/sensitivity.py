from pathlib import Path
import numpy as np,pandas as pd, scipy,sys,gzip
out=Path('tests/P278')
root=Path('../analysis/revision/batch')
sys.path.insert(0,str(root))
import refit as b
print(sys.version,np.__version__,pd.__version__,scipy.__version__)
pair=b.PAIRS[1]
def diff(d,y,exact):
 return -b.block_effects(d,y,pair,exact)
toy=pd.DataFrame(dict(site=[1,1],trip=['a','a'],batch=[0,0],compartment=['Deep','RootAdjacent']))
assert (diff(toy,np.array([[1,0,1],[0,1,1]]),True).values==[1,-1,0]).all()
d,a,n,e=b.load()
a[:,np.isin(n,list(e))]=0
a*=100/a.sum(1,keepdims=True)
assert np.isfinite(a).all() and a.min()>=0
ids=['F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34','T5Sr2__self_SemiBin_354::T5Sr2_657355_12']
m={}
for line in gzip.open(b.INPUTS/'og_by_species.tsv.gz','rt'):
 if line.startswith(tuple(ids)):
  k,_,s=line.strip().split('\t')
  m[k]=set(s.split(','))
D,C=map(m.get,ids)
L=set(pd.read_table('tests/P276/linked.tsv').genome)
assert L==set(pd.read_table('tests/P277/data.tsv').genome) and L<=D&C
groups=dict(D=D,C=C,L=L,other=(D&C)-L,Donly=D-C,Conly=C-D)
assert list(map(len,groups.values()))==[47,159,27,7,13,125] and D|C<=set(n)
tax=pd.read_table(b.INPUTS/'taxonomy_r232.tsv').set_index('genome').canonical_gtdb_r232_classification.str.split(';').str[3]
g=sorted(D|C)
orders=tax.loc[g].values
assert not pd.isna(orders).any()
A=a[:,pd.Index(n).get_indexer(g)]
W=np.array([[x in s for s in groups.values()] for x in g],float)
print('excluded',e&set(g))
B={l.split('::')[0] for l in open('tests/P282/forward')}|{'V14PRr1__self_SemiBin_1092'}
assert len(B)==7 and B<C-D
Y=diff(d[d.batch_status=='complete'],A,True)
Y.columns=g
T=pd.DataFrame({k:Y[sorted(v)].sum(axis=1) for k,v in dict(profile=B,residual=C-D-B,allC=C).items()})
T['margin']=T.residual-T.allC/2
T.to_csv('tests/P282/site.tsv',sep='\t')
print(T.mean())
print(np.quantile(T.values[np.random.default_rng(20261216).integers(len(T),size=(10000,len(T)))].mean(1),[.025,.975],axis=0))
