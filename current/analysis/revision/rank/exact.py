from pathlib import Path
import pandas as pd,numpy as np,gzip,re
from collections import Counter
from scipy.stats import false_discovery_control
d=Path(__file__).resolve().parent
def read(p):return pd.read_table(d/p)
t=read('../../sorting_draft/inputs/taxonomy_r232.tsv').set_index('genome').canonical_gtdb_r232_classification.str.split(';').str[4].to_dict()
h=read('../habitat_tests_by_family.tsv.gz').dropna(subset=['t_km','q_km']).set_index('family')
groups={}
with gzip.open(d/'../../sorting_draft/inputs/og_by_species.tsv.gz','rt') as f:
 for l in f:
  k,_,g=l.strip().split('\t')
  if k not in h.index:continue
  a=g.split(',');c=Counter(t[i] for i in a)
  groups[k]=(len(a),min(c,key=lambda x:(-c[x],x)))
h[['n','lineage']]=pd.DataFrame.from_dict(groups,orient='index').loc[h.index]
h['bin']=np.searchsorted([30,50,100,200,400,800,1600],h.n,side='right')
a=read('../biology/evidence/reported_function_groups.tsv').iloc[1:]
s=h.pfam.fillna('')+' | '+h.desc.fillna('')
X=np.stack([s.map(lambda v:bool(regex.search(v))).values for regex in (re.compile(r'\bDUF421\b' if r.function=='DUF421' else r.pattern) for r in a.itertuples())],axis=1)
assert X.shape==(86554,25)
rng=np.random.default_rng(31246)
b=read('../biology/results/all_marker_calls.tsv.gz').query("analysis=='same_batch' and habitat=='east'")
east=(h.habitat_marker_km & h.t_km.gt(0)).values
assert east.sum()==289
from scipy.stats import hypergeom
for name,mask in [('screen',east),('matched',east&h.index.isin(b.family)),('priority',np.asarray(h.priority_km & h.t_km.gt(0)))]:
 counts=X[mask].sum(axis=0)
 pdf=[np.ones(1) for _ in range(25)]
 for idx in h.groupby(['bin','lineage']).indices.values():
  n=mask[idx].sum()
  if not n:continue
  for i,t in enumerate(X[idx].sum(0)):
   if t:pdf[i]=np.convolve(pdf[i],hypergeom.pmf(np.arange(min(t,n)+1),len(idx),t,n))
 assert all(abs(q.sum()-1)<1e-8 for q in pdf)
 tail=[q[c:].sum() for c,q in zip(counts,pdf)]
 adj=[min(1,max(v*(25-j) for j,v in enumerate(sorted(tail)) if v<=p)) for p in tail]
 tab=pd.DataFrame(dict(pattern=a.function,observed=counts,probability=tail,holm=adj))
 print(name,mask.sum(),tab[tab.holm<.05].to_string(index=False))
 tab.to_csv(Path(__file__).parent/(name+'.tsv'),sep='\t',index=False)
