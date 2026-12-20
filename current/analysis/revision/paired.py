"""Reconstruct carrier shares from genome columns, match library batches and verify EC effects."""
from pathlib import Path
import pandas as pd,numpy as np,gzip
from scipy import sparse,stats
out=Path(__file__).resolve().parent
def read(n):return pd.read_csv(out/n,sep='\t')
i='../sorting_draft/inputs/'
d=read(i+'design.tsv').query('included == True').reset_index(drop=True)
ids=read(i+'mag_index.tsv').set_index('mag_id').mag_index
a=sparse.load_npz(out/i/'sample_by_mag_coverm_relative_abundance.npz').toarray()[d.sample_index].astype(float)
a[:,ids.loc[(out/i/'excluded_genomes.txt').read_text().strip()]]=0
a/=a.sum(1)[:,None]
h=read('convergence.tsv').query('paired')
match=read('environment/results/conductivity_matched_markers.tsv').query("scheme=='broad_primary'")
desired=set(h.family)|set(match.sodium_osmotic_family)|set(match.control_family)
Y={}
with gzip.open(out/i/'og_by_species.tsv.gz','rt') as f:
 for line in f:
  name,_,mags=line.strip().split('\t')
  if name in desired:Y[name]=a[:,ids.loc[mags.split(',')]].sum(1)
y=pd.DataFrame(Y)
batch=read(i+'library_batches.tsv').query("assay=='shotgun' and not is_control").drop_duplicates('library_id',keep=False).set_index('library_id')
b=d[['sample_id','site','trip','compartment']].join(batch[['extraction_kit','library_kit','instrument_id','run_number','flowcell']],on='sample_id',validate='1:1')
rng=np.random.default_rng(20261216);results=[]
for v,(u,w) in dict(RS=('RootAdjacent','Surface'),RD=('RootAdjacent','Deep'),DS=('Deep','Surface')).items():
 t=h[h.variable==v].set_index('family')
 for group in [['site','trip'],['site','trip','extraction_kit','library_kit','instrument_id','run_number','flowcell']]:
  m=b.join(y[t.index]).groupby(group+['compartment'])[t.index].mean()
  diff=(m.xs(u,level=-1)-m.xs(w,level=-1)).dropna().groupby(['site','trip']).mean().groupby('site').mean()*100
  assert len(diff)>0
  idx=rng.integers(len(diff),size=(10000,len(diff)))
  for name,z in diff.items():
   lo,hi=np.quantile(z.values[idx].mean(1),[.025,.975])
   results.append((name,v,len(group)>2,len(z),z.mean(),lo,hi,t.loc[name,'direction'],t.loc[name,'desc']))
res=pd.DataFrame(results,columns='family variable matched sites points low high direction desc'.split())
res['concordant']=(res.points>0)==res.direction.eq('+')
res.to_csv(out/'paired.tsv',sep='\t',index=False)
print(res.groupby(['variable','matched']).agg({'sites':'first','concordant':['sum','size']}))
print(res[res.desc.str.contains('YCII|Chromate',na=False)].to_string(index=False))
ec=read('inputs/conductivity_by_site.tsv').set_index('site')
x=np.log10(d.site.map(ec.ec_site_uS_cm)).values
z=d.transect_km.values/1000;knots=np.quantile(d.groupby('site').transect_km.mean()/1000,np.arange(6)/5)
Z=np.stack([((z-k).clip(0)**3-(z-knots[-1]).clip(0)**3)/(knots[-1]-k) for k in knots[:-1]],axis=1)
X=np.column_stack([np.ones(len(z)),z,Z[:,:-1]-Z[:,[-1]],np.log1p(d.post_qc_reads.fillna(0)),pd.get_dummies(d[['trip','compartment','extraction_kit']].fillna('missing'),dtype=float),x])
wt=1/d.groupby('site').site.transform('count').values
block=d.site.map({s:j//10 for j,s in enumerate(d.groupby('site').transect_km.mean().sort_values().index)}).values
pred=read('environment/results/conductivity_model_effects.tsv').query("model=='spatial_spline' and scheme=='broad_primary'").set_index('outcome')
def test(E,key):
 Xw=X*np.sqrt(wt[:,None]);P=np.linalg.pinv(Xw);b=P@(E*np.sqrt(wt))
 se=np.linalg.norm(np.bincount(block,weights=P[-1]*np.sqrt(wt)*(E-X@b)))*np.sqrt(6/5*545/(546-np.linalg.matrix_rank(X)))
 ci=b[-1]+np.array([-1,1])*stats.t.ppf(.975,5)*se
 np.testing.assert_allclose([b[-1],*ci],pred.loc[key,['slope_per_tenfold_ec','ci_low','ci_high']].values.astype(float),atol=1e-8)
 print(key,b[-1],ci)
norm=(y-np.average(y,axis=0,weights=wt))
norm/=np.sqrt(np.average(norm**2,axis=0,weights=wt))
test((norm[match.sodium_osmotic_family].mean(axis=1)-norm[match.control_family].mean(axis=1)).values,'matched_difference')
for fam,key in [(match.sodium_osmotic_family,'sodium_osmotic_points'),(match.control_family,'matched_east_markers_points')]:
 test(100*y[fam].mean(axis=1).values,key)
# Delete each matched pair in turn and check the coefficient by partial regression.
a1=norm[match.sodium_osmotic_family].values
a2=norm[match.control_family].values
A=a1-a2
D=(A.sum(axis=1,keepdims=True)-A)/(A.shape[1]-1)
W=np.sqrt(wt[:,None]); XX=X*W;DD=D*W
partial=XX[:,-1]-XX[:,:-1]@np.linalg.lstsq(XX[:,:-1],XX[:,-1],rcond=None)[0]
u=partial@DD/(partial@partial)
P=np.linalg.pinv(XX)
coef=P@DD
np.testing.assert_allclose(coef[-1],u,atol=1.e-10)
np.testing.assert_allclose(u.mean(),pred.loc['matched_difference','slope_per_tenfold_ec'],atol=1.e-10)
score=P[-1,:,None]*(DD-XX@coef)
se=np.linalg.norm(np.array([score[block==j].sum(0) for j in range(6)]),axis=0)*np.sqrt(6/5*545/(546-np.linalg.matrix_rank(X)))
bound=stats.t.ppf(.975,5)*se
leave=match.iloc[:,:2].assign(delta=u,low=u-bound,high=u+bound)
leave.to_csv(out/'leave_pair.tsv',sep='\t',index=False)
print(leave.delta.min(),leave.delta.max(),sum((leave.low<0)&(leave.high>0)))
