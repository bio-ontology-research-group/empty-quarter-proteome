import sys,numpy as np,pandas as pd, scipy
sys.path.insert(0,'../../../analysis/revision/batch')
import refit as r
print(sys.version,np.__version__,pd.__version__,scipy.__version__)
f='30PRr3__self_SemiBin_152_sub::30PRr3_1046076_3'
c=pd.read_csv('calls',sep='\t',header=None,usecols=[0,6,7,11],keep_default_na=False)
pilot=pd.read_csv('../P050/audit.tsv',sep='\t')
assert pilot.iloc[0].gene in set(c[6]) and pilot.iloc[0].gene[:-1]+'3' not in set(c[6])
assert c[11].eq('COG3795').all() and c[6].is_unique
assert set(c.loc[c[7]==f,6])==set(pilot.gene)
d,a,n,e=r.load()
t=r.read(r.INPUTS/'taxonomy_r232.tsv').set_index('genome')
tax=t.iloc[:,-1].str.split(';')
P=set(t.index[tax.str[1]=='p__Actinomycetota']).intersection(n)-e
coverage=pd.read_csv('coverage',sep=' ',header=None,index_col=0)
print('coverage',len(P),len(P-set(coverage.index)),coverage.loc[sorted(P),2].min())
assert not P-set(coverage.index)
print("no annotations",sum(coverage.loc[sorted(P),2]==0))
F=P&set(c.loc[c[7]==f,0]); other=P&set(c.loc[c[7]!=f,0]); O=other-F
order=tax.str[3]
def orders(s):return set(order.loc[sorted(s)])
shared=orders(F)&orders(O)
print('F O both union families shared',len(F),len(O),len(F&other),len(F|O),c[c[0].isin(P)][7].nunique(),sorted(shared))
assert min(len(F),len(O))>=20 and len(shared)>=2
d=d[d.batch_status.eq('complete')]
a[:,np.isin(n,list(e))]=0
def total(s):return a[:,np.isin(n,list(s))].sum(1)
def calc(tag,keep=P,data=d,den=a.sum(1)):
 y=100*np.stack([total(s&keep) for s in [F,O,F|O]],1)/den[:,None]
 assert np.isfinite(y[data.index]).all()
 z=r.block_effects(data,y,r.PAIRS[0],True)
 z.columns=['F','O','U']
 assert np.allclose(z.F+z.O,z.U)
 if tag=='primary':
  ok=set()
  for (site,trip,b),g in data[data.compartment.isin(r.PAIRS[0][1:])].groupby(['site','trip','batch']):
   if g.compartment.nunique()==2 and (y[g.index]>0).any(0).all():ok.add(site)
  print('both detected',len(ok))
  assert len(z)>=30 and len(ok)>=20
  z.to_csv('sites.tsv',sep='\t')
  for k in [1,10]:
   blocks=(z.index.to_numpy()-1)//k
   u=np.unique(blocks)
   draws=np.random.default_rng(51).choice(u,(10000,len(u)))
   weights=np.stack([(draws==b).sum(1) for b in blocks],1)
   print(k,len(u),np.quantile(weights@z.values/weights.sum(1)[:,None],[.025,.975],axis=0))
 print(tag,len(z),*z.mean())
calc('primary')
for trip in sorted(d.trip.unique()):calc('omitTrip'+str(trip),data=d[d.trip!=trip])
for o in sorted(orders(F|O)):calc('omit'+o,P-set(order.index[order==o]))
calc('shared',set(order.index[order.isin(shared)]))
calc('quality',set(t.index[(t.checkm_completeness>=90)&(t.contamination<=5)]))
calc('within',den=total(P))
