import pandas as pd,numpy as np,gzip
from scipy.spatial import cKDTree
from scipy.stats import wilcoxon
t=pd.read_table('data/genes.tsv');t['mag']=t.ct.str.split(':').str[0]
r=pd.read_table('raw/PRJEB52014.tsv')
r['time']=r.sample_alias.str[9:-2].astype(float)
r['rep']=r.sample_alias.str[8]
r['lane']=r.run_accession.map(pd.read_table('results/library.tsv').set_index('run_accession').lane)
Y=pd.read_table('data/rna_counts.tsv')[r.run_accession].values
r['mapped']=Y.sum(0)
r[['sample_alias','run_accession','time','rep','lane','mapped']].sort_values('time').to_csv('replayed_library.tsv',sep='\t',index=False)
print(Y.sum(),t.mag.nunique(),len(t),t.hydro.sum(),pd.crosstab(r.time,r.lane))
valid=t[(t.full==1)&(t.hasX==0)]
pairs=[]
for mag,b in valid.groupby('mag'):
 a=b[b.hydro==1];c=b[b.hydro==0]
 def loc(d):return np.array([np.log(d.length)/.2,d.gc/.04]).T
 dist,idx=cKDTree(loc(c)).query(loc(a),k=5)
 for j in np.where(dist[:,-1]<=1.5)[0]:pairs.append([a.index[j],*c.index[idx[j]]])
p=np.array(pairs)
np.savetxt('replayed_matches.tsv',p,fmt='%i',delimiter='\t')
X=Y[p]
print(len(p),valid.hydro.sum(),X[:,0].sum(),X[:,1:].sum()/5)
rng=np.random.default_rng(515)
rows=[]
for desc,mask in [('all',np.ones(len(p),bool)),('short',t.length.values[p[:,0]]<100),('long',t.length.values[p[:,0]]>=100),('cap',np.ones(len(p),bool))]:
 Z=X[mask];m=t.mag.values[p[mask,0]]
 if desc=='cap':Z=np.minimum(Z,5)
 for phase,cond in [('early',r.time.isin([.25,.5])),('dry',r.time==0),('late',r.time==55),('drying',r.time.isin([29,39]))]:
  for rep in ['CEF','C','E','F']:
   def counts(w):
    V=Z[:,:,(w&r.rep.isin(list(rep))).values].sum(2)
    return np.stack([V[:,0],V[:,1:].mean(1)],axis=1)
   z=pd.DataFrame(np.hstack([counts(cond),counts(r.time.isin([3,6,12]))])).groupby(m).sum()
   a,b,c,d=z.values.T
   # Compare within genomes, weighting each by its informative read counts (Mantel-Haenszel).
   tot=np.maximum(a+b+c+d,1)
   num=a*d/tot;den=b*c/tot
   def ratio(i):return num[i].sum(-1)/den[i].sum(-1)
   ci=np.quantile(ratio(rng.integers(0,len(a),(4000,len(a)))),[.025,.975])
   rows.append([desc,phase,rep,len(a),sum(num>den),sum(num<den),ratio(slice(None)),*ci])
o=pd.DataFrame(rows,columns='subset phase rep n up down OR low high'.split())
print(o[o.rep=='CEF'].round(3).to_string(index=False))
o.to_csv('replayed_rna.tsv',index=False,sep='\t')

pd.testing.assert_frame_equal(o,pd.read_table('results/rna.tsv'),check_dtype=False)
np.testing.assert_array_equal(p,np.loadtxt('results/matches.tsv',dtype=int))
print('All primary matched sets and RNA estimates agree.')
