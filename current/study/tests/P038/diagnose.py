import pandas as pd,numpy as np,gzip,sys
from pathlib import Path
from itertools import product
p=Path('../analysis/sorting_draft/inputs')
print(sys.version,pd.__version__,np.__version__)
def read(k):return pd.read_table(p/(k+'.tsv'),index_col=0)
t=read('taxonomy_r232').iloc[:,-1].str.split(';')
q=read('q4_species_pref')
g=read('genome_traits')
ids=dict(zip(open('tests/P036/ids').read().split(),['M32','M33']))
calls=pd.read_table('tests/P036/calls.tsv')
s={}
for line in gzip.open(p/'og_by_species.tsv.gz','rt'):
 k,_,v=line.strip().split('\t')
 if k in ids:
  i=ids[k]
  s[i]=set(v.split(','))
  v=set(calls[calls.label==i].id.str.split('::').str[0]);print(i,len(v),len(s[i]),list(v-s[i])[:4],list(s[i]-v)[:4])
 if len(s)==2:break
quit()
def shift(x,y):return x-y
assert shift(45,5)==40 and shift(5,45)==-40 and shift(5,5)==0
print([len(v) for v in s.values()],len(set.intersection(*s.values())))
a=g[['completeness','contamination','gc_pct','size_bp']].join(q).assign(gen=t.str[5],fam=t.str[4])
a=a.drop(index=open(p/'excl_pass90.txt').read().split()).query('gen!="g__" and km_all_nsite>=10 and km_all==km_all')
a['state']=a.index.map(lambda x:''.join(i for i in s if x in s[i]))
print(a.state.value_counts())
w=pd.DataFrame(dict(comp=a.completeness/10,cont=a.contamination/5,gc=a.gc_pct/10,size=np.log(a.size_bp),prev=np.log(a.prev)))
assert np.isfinite(w).all().all()
for i in ids.values():
 rows=[]
 for gen,b in a.groupby('gen'):
  pairs=product(b.index[b.state==i],b.index[b.state==''])
  best=min(((w.loc[x]-w.loc[y]).abs().sum(),x,y) for x,y in pairs) if i in set(b.state) and '' in set(b.state) else None
  if best:
   d,x,y=best
   assert b.fam.nunique()==1 and b.fam[x]!='f__'
   row=dict(gen=gen,fam=b.fam[x],carrier=x,control=y,d=d,**(w.loc[x]-w.loc[y]))
   for z in ('all','odd','even'):
    k='km_'+z
    if (b.loc[[x,y],k+'_nsite']>=10).all():row[z]=shift(b[k][x],b[k][y])
   rows.append(row)
 r=pd.DataFrame(rows)
 print(i,len(r),r.fam.nunique())
 if len(r)<15 or r.fam.nunique()<8:break
 r.to_csv('tests/P038/'+i+'.tsv',sep='\t',index=False)
 print(r[['all','odd','even']].agg(['count','median']),r[w.columns].mean())
 rng=np.random.default_rng(381)
 blocks=[b['all'].values for _,b in r.groupby('fam')]
 print('CI',np.quantile([np.median(np.concatenate([blocks[j] for j in js])) for js in rng.integers(len(blocks),size=(10000,len(blocks)))],[.0125,.9875]),'min omitted',min(r.loc[r.fam!=f,'all'].median() for f in r.fam.unique()))
