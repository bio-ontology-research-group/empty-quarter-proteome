from pathlib import Path
import pandas as pd,numpy as np,networkx as nx,platform
def components(fams,orders):
 g=nx.Graph()
 for k in fams:
  g.add_node(k)
  for o in orders[k]:g.add_edge(k,('order',o))
 return sorted(sorted(c&fams) for c in nx.connected_components(g))
assert components(set('abcd'),dict(a='x',b='y',c='xy',d='z'))==[['a','b','c'],['d']]
print(platform.python_version(),pd.__version__,np.__version__,nx.__version__)
root=Path('../analysis')
p=root/'sorting_draft/inputs'
def read(path,**kw):return pd.read_csv(path,sep='\t',**kw)
tax=read(p/'taxonomy_r232.tsv',index_col=0).drop((p/'excluded_genomes.txt').read_text().split()).canonical_gtdb_r232_classification.str.split(';').str[3].fillna('o__')
M=set(read('tests/P068/rows.tsv',usecols=['family']).family)
a=read(p/'og_annot.tsv.gz',usecols=[0,4],header=None,skiprows=1)
K=set(a.loc[a[4]=='ko:K02392',0])
b=read(p/'og_by_species.tsv.gz',header=None,usecols=[0,2])
B=b[b[0].isin(K|M)].set_index(0)[2].str.split(',').explode()
B=B[B.isin(tax.index)]
C=B.groupby(level=0).agg(set)
original=set(B[B.index.isin(M)])
O=B.map(tax).groupby(level=0).agg(set)
R=read(root/'revision/batch/results/robust_full_RD.tsv.gz',index_col='family',usecols=['family','tree_t','screen_t','t'])
complete=set(R.index[np.isfinite(R.astype(float)).all(axis=1)])
assert len(tax)==5437 and len(M)==18 and len(K&M)==2 and M<=set(C.index)
F=(K-M)&set(C.index)
print('missing',len(K-set(C.index)),'other',len(F))
size={k for k in F if len(C[k])>=20}
clean={k for k in F if C[k].isdisjoint(original)}
for label,pool in [('all',F),('size',size),('size and complete',size&complete),('size and clean',size&clean),('eligible',size&clean&complete)]:
 print(label,len(pool),len(components(pool,O)))
for k in sorted(F):
 print(k,len(C[k]),len(C[k]&original),len(O[k]),k in complete,sep='\t')
# Maximum possible number of groups after discarding arbitrary bridge families
from itertools import combinations
print('max mutually order-disjoint among size-qualified',max(n for n in range(len(size)+1) if any(all(O[i].isdisjoint(O[j]) for i,j in combinations(s,2)) for s in combinations(size,n))))
