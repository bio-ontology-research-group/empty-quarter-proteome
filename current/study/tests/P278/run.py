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
for exact in [True,False]:
 t=d[d.batch_status=='complete'] if exact else d
 z=diff(t,A,exact)
 y=pd.DataFrame(z.values@W,index=z.index,columns=groups)
 assert np.allclose(y.D,y.L+y.other+y.Donly) and np.allclose(y.C,y.L+y.other+y.Conly)
 y['marginD']=y.L-y.D/2
 y['marginC']=y.L-y.C/2
 bs=np.random.default_rng(20261216).integers(len(y),size=(10000,len(y)))
 lo,hi=np.quantile(y.values[bs].mean(1),[.025,.975],axis=0)
 tab=pd.DataFrame(dict(mean=y.mean(),low=lo,high=hi))
 ref=pd.read_table(root/'results/paired_examples_carrier_effects.tsv').query('contrast=="RD" and exact==@exact').set_index('family').loc[ids]
 assert (ref.sites==len(y)).all() and len(y)>=30
 assert np.allclose(tab.values[:2],-ref[['points','high','low']].values,atol=1e-8,rtol=0)
 print(exact,len(y),tab,sep='\n')
 print('shares',y.L.mean()/y[['D','C']].mean())
 y.to_csv(out/f'sites{exact}.tsv',sep='\t',index_label='site')
 if exact:
  om={f'site{i}':y.drop(i).mean().values[:6] for i in y.index}
  for o in sorted(set(orders)):
   om[o]=z.mean().values@(W*(orders!=o)[:,None])
  v=pd.DataFrame(om,index=groups).T
  v['gate']=(v.D>0)&(v.C>0)&(v.L>v.D/2)&(v.L<v.C/2)
  v.to_csv(out/'omit.tsv',sep='\t')
  print(v.groupby(v.index.str.startswith('site')).gate.agg(['sum','size']))
  print(v.loc['o__Mycobacteriales'])
