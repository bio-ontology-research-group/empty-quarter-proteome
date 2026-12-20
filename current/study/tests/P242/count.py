import pandas as pd
from Bio import Phylo
import sys,Bio
print(sys.version,pd.__version__,Bio.__version__)
a=pd.read_table('../P239/pairs.tsv').query('focal').drop(columns='focal').rename(columns={'anchor':'focal'})
b=pd.read_table('../P241/results.tsv').rename(columns={'A':'hit'}).drop_duplicates(['focal','near','hit'])
k=['bin','order','focal','near','hit']
u=a[k].merge(b[k],how='outer',indicator=True)
assert u.focal.is_unique
assert set(u[u._merge=='both'].hit)=={True,False}
print(pd.crosstab(u._merge,u.hit))
m=pd.concat(pd.read_table('../P046/'+str(i)+'.tsv') for i in [-1,0,1]).rename(columns={'gene':'focal','genome':'bin'})
u=u.merge(m[['bin','order','focal','flag','copies']],how='left',validate='1:1')
assert not u.flag.isna().any()
t={i.name for i in Phylo.read('../../../analysis/sorting_draft/inputs/bac120.tree','newick').get_terminals()}
for z in [u[u.hit],u[u.hit & ~u.flag],u[u.hit & ~u.flag & (u.copies==1)]]:
 print(len(z),z.bin.nunique(),z.order.nunique(),len(set(z.bin)-t))
print(a[a.hit].nf.value_counts())
u.to_csv('union.tsv',index=False,sep='\t')
import gzip
fam=dict(zip(a.focal,a.nf))
want=set(b.focal)
for line in gzip.open('../P241/candidates.gz','rt'):
 i,j,_,g,*_=line.split()
 if i in want:assert fam.setdefault(i,g)==g
print(u[u.hit].focal.map(fam).value_counts())
