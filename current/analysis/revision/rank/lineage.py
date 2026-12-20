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
obs=X[east].sum(0)
draw=np.zeros((10000,25),dtype=int)
fixed=0
for idx in h.groupby(['bin','lineage']).indices.values():
 n=east[idx].sum()
 if not n:continue
 if n==len(idx):fixed+=n;draw+=X[idx].sum(0);continue
 if n==1:draw+=X[rng.choice(idx,size=len(draw))];continue
 for j in range(0,len(draw),200):
  ids=rng.random((200,len(idx))).argpartition(n-1,axis=1)[:,:n]
  draw[j:j+200]+=X[idx[ids]].sum(1)
p=(1+(draw>=obs).sum(0))/10001
r=pd.DataFrame(dict(pattern=a.function,observed=obs,retained=X[east & h.index.isin(b.family)].sum(0),mean=draw.mean(0),tail=p,holm=np.minimum(1,pd.Series(p).sort_values().mul(np.arange(25,0,-1)).cummax().sort_index().values)))
print(fixed,r.query('observed>0').to_string(index=False))
r.to_csv(d/'lineage.tsv',sep='\t',index=False)
