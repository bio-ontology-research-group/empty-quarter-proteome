import pandas as pd,numpy as np,sys
from pathlib import Path
from itertools import product
p=Path('../analysis/sorting_draft/inputs')
print(sys.version,pd.__version__,np.__version__)
def read(k):return pd.read_table(p/(k+'.tsv'),index_col=0)
t=read('taxonomy_r232').iloc[:,-1].str.split(';')
q=read('q4_species_pref')
g=read('genome_traits')
m=pd.read_table('tests/P105/model.tsv',index_col=0)
assert len(m)==3581 and m[m.keep].x.sum()==353
a=g[['completeness','contamination','gc_pct','size_bp']].join(q).assign(gen=t.str[5],fam=t.str[4])
a=a.drop(index=open(p/'excl_pass90.txt').read().split()).query('gen!="g__" and fam!="f__"').join(m[['x','keep']],how='inner').dropna(subset=['gen','fam'])
w=pd.DataFrame(dict(comp=a.completeness/10,cont=a.contamination/5,gc=a.gc_pct/10,size=np.log(a.size_bp),prev=np.log(a.prev)))
assert np.isfinite(w).all().all()
def best(b):
 return min((((w.loc[x]-w.loc[y]).abs().sum(),x,y) for x,y in product(b.index[b.x==1],b.index[b.x==0])),default=None)
def shift(x,y):return x-y
assert shift(45,5)==40 and shift(5,45)==-40 and shift(5,5)==0 and best(a[a.x==0].head()) is None
for name,h in [('ABC',a[a.keep]),('M05',a)]:
 rows=[]
 for gen,b in h.groupby('gen'):
  pair=best(b)
  if pair:
   d,x,y=pair
   assert b.fam.nunique()==1
   rows.append(dict(gen=gen,fam=b.fam[x],carrier=x,control=y,d=d,**(w.loc[x]-w.loc[y])))
 r=pd.DataFrame(rows)
 print(name,len(h),h.x.sum(),len(r),r.fam.nunique())
 print(r.head(1).to_string(index=False))
 if len(r)<15 or r.fam.nunique()<8:break
 for z in ('all','odd','even'):
  k='km_'+z
  s=q[k].where(q[k+'_nsite']>=10)
  r[z]=shift(r.carrier.map(s),r.control.map(s))
 r.to_csv('tests/P107/'+name+'.tsv',sep='\t',index=False)
 print(r[['all','odd','even']].agg(['count','median']),r[w.columns].mean().abs())
 if name=='M05':break
 rng=np.random.default_rng(107)
 blocks=[b['all'].values for _,b in r.groupby('fam')]
 print('CI',np.quantile([np.median(np.concatenate([blocks[j] for j in js])) for js in rng.integers(len(blocks),size=(20000,len(blocks)))],[.025,.975]),'min omitted',min(r.loc[r.fam!=f,'all'].median() for f in r.fam.unique()))
