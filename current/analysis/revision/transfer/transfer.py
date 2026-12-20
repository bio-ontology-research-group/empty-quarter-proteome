"""Cross-block and cross-phylum prediction of the ordering of paired communities."""
from pathlib import Path
import gzip,itertools
import pandas as pd,numpy as np
from scipy import sparse
O=Path(__file__).resolve().parent
I=O.parents[1]/'sorting_draft/inputs'
def read(p,**kw):return pd.read_table(p,**kw)
d=read(I/'design.tsv').query('included').reset_index(drop=True)
ids=read(I/'mag_index.tsv').set_index('mag_id').mag_index.sort_values()
assert np.array_equal(ids.values,np.arange(len(ids)))
ids=ids.drop((I/'excluded_genomes.txt').read_text().strip())
a=sparse.load_npz(I/'sample_by_mag_coverm_relative_abundance.npz').toarray()[d.sample_index][:,ids.values].astype(float)
a/=a.sum(1,keepdims=True)
tax=read(I/'taxonomy_r232.tsv').set_index('genome').loc[ids.index].canonical_gtdb_r232_classification
phy=tax.str.split(';').str[1]
fam=tax.str.split(';').str[:5].str.join(';')
assert phy.notna().all() and fam.notna().all()
b=read(I/'library_batches.tsv').query("assay=='shotgun' and not is_control").drop_duplicates('library_id',keep=False).set_index('library_id')
keys=['site','trip','extraction_kit','library_kit','instrument_id','run_number','flowcell']
z=d[['site','trip','compartment','sample_id']].join(b[keys[2:]],on='sample_id',validate='1:1')
site_order=d.groupby('site').transect_km.mean().sort_values().index
blocks=pd.Series(np.arange(len(site_order))//10,index=site_order)
m=z.join(pd.DataFrame(a)).groupby(keys+['compartment'])[list(range(len(ids)))].mean()
def contrast(x,y):
 h=(m.xs(x,level=-1)-m.xs(y,level=-1)).dropna().groupby(['site','trip']).mean().groupby('site').mean()
 return h,blocks.loc[h.index].to_numpy()
anno=read(O.parent/'annotations/reconciled_families.tsv.gz',usecols=['og','release_unassigned','methods_unassigned','release_informative']).set_index('og')
h=read(O.parent/'habitat_tests_by_family.tsv.gz',usecols=['family','cls']).set_index('family')
U=set(h.index[h.cls.eq('match, no function')])&set(anno.index[anno.release_unassigned])
K=set(h.index[h.cls.eq('known function')])&set(anno.index[anno.release_informative.gt(0)])
assert not U&K
index=ids.reset_index().reset_index().set_index('mag_id')['index'].to_dict()
r=[];c=[];names=[]
with gzip.open(I/'og_by_species.tsv.gz','rt') as f:
 for line in f:
  name,_,mags=line.strip().split('\t')
  if name not in K and name not in U:continue
  j=[index[g] for g in mags.split(',') if g in index]
  if len(j)<20:continue
  r.extend(j);c.extend([len(names)]*len(j));names.append(name)
X=sparse.csr_matrix((np.ones(len(r)),(r,c)),shape=(len(ids),len(names)))
assert X.max()==1
# subtract the equal-genome taxonomic family mean separately within each sample
G=sparse.csr_matrix(pd.get_dummies(fam,dtype=float).values)
P=G@sparse.diags(1/np.asarray(G.sum(0)).ravel())@G.T
R=sparse.eye(len(ids))-P
multi=np.asarray(((sparse.csr_matrix(pd.get_dummies(phy,dtype=float).values).T@X)>0).sum(0)).ravel()>=2
groups={'unassigned':np.isin(names,list(U))&multi,'assigned':np.isin(names,list(K))&multi}
print(len(ids),len(names),phy.value_counts().head(),[(k,v.sum()) for k,v in groups.items()],flush=True)
rows=[];sites=[];edges=[]
for label,(u,w) in dict(RS=('RootAdjacent','Surface'),RD=('RootAdjacent','Deep'),DS=('Deep','Surface')).items():
 t,bl=contrast(u,w)
 D=np.asarray(R@t.values.T).T
 assert np.abs(D@G).max()<1e-10
 sign=np.array(list(itertools.product([1,-1],repeat=6)))[:,bl]
 use=(bl[:,None]!=bl)
 print(label,np.bincount(bl))
 for k,sel in groups.items():
  F=X[:,sel].tocsr()
  W=np.asarray(D@F)
  same=np.zeros((len(D),len(D)))
  top=None
  for ph in phy.value_counts().index:
   ix=phy.values==ph
   H=np.asarray(D[:,ix]@F[ix])
   same+=H@H.T
   if top is None:top=H
  for rule,B in [('pooled',W@W.T),('cross',W@W.T-same),('omit_largest',(W-top)@(W-top).T-(same-top@top.T))]:
   # Each site's score uses the mean difference from all other geographic blocks.
   gram=B*use/use.sum(1,keepdims=True)
   scores=(sign@gram.T)*sign
   accuracy=(np.where(scores>0,1,np.where(scores==0,.5,0))).mean(1)
   rows.append([label,k,rule,int(sel.sum()),len(t),len(set(bl)),int((scores[0]>0).sum()),accuracy[0],np.mean(accuracy>=accuracy[0])])
   sites.extend([label,k,rule,int(s),j,v] for s,j,v in zip(t.index,bl,scores[0]))
   edges.extend([label,k,rule,int(s),int(q),gram[i,j]] for i,s in enumerate(t.index) for j,q in enumerate(t.index) if use[i,j])
out=pd.DataFrame(rows,columns='contrast group rule families sites blocks correct accuracy p'.split())
out['holm']=np.nan
idx=out.query("rule=='cross'").sort_values('p').index
out.loc[idx,'holm']=np.minimum(1,np.maximum.accumulate(out.loc[idx,'p'].values*np.arange(len(idx),0,-1)))
for fn,v in [('summary',out),('sites',pd.DataFrame(sites,columns='contrast group rule site block score'.split())),('edges',pd.DataFrame(edges,columns='contrast group rule test train weight'.split()))]:
 v.to_csv(O/(fn+'.tsv'),sep='\t',index=False)
print(out.to_string(index=False))
