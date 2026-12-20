"""Estimate changes in contrasts from discovery to held-out clades and campaigns."""
import numpy as np,pandas as pd,duckdb as db,sys
sys.path.insert(0,'../batch')
import refit as r
db.execute('set threads=8')
f='../../sorting_draft/inputs/'
tax=pd.read_table(f+'taxonomy_r232.tsv').rename(columns={'genome':'mag'})
tax=tax[~tax.mag.isin(open(f+'excluded_genomes.txt').read().split())].reset_index(drop=True)
tax['m']=tax.index
tax['cl']=tax.canonical_gtdb_r232_classification.str.split(';').str[4]
tax=tax.merge(pd.read_table(f+'genome_traits.tsv'),on='mag',validate='1:1',suffixes=('','_orig')).set_index('mag')
tax=tax[tax.cl.str.len()>3].copy()
tax['size']=np.log(tax.size_bp);tax['frag']=np.log(tax.n_contigs)
fields=['checkm_completeness','contamination','size','frag','coding_density','gc_pct','depth']
v,a,n,e=r.load()
sites=v.groupby('site').transect_km.mean().sort_values().index
def measures(w):
 q=pd.DataFrame(index=n)
 for pair in r.PAIRS:
  k=pair[0]+'_all'
  _,y=r.comparison_sites(w,a,pair,False)
  q[k]=r.average_finite(y);q[k+'_n']=np.isfinite(y).sum(0)
 km=w.groupby('site').transect_km.mean().sort_values()
 mat=np.vstack([a[w[w.site==i].index].mean(0) for i in km.index])
 with np.errstate(invalid='ignore'):
  q['km_all']=(mat*km.values[:,None]).sum(0)/mat.sum(0)
 q['km_all_nsite']=(mat>0).sum(0)
 return q
def make(mode,split):
 w=v[v.trip.isin(['trip1','trip3','trip5'] if split=='odd' else ['trip2','trip4'])]
 if mode=='west_removed':w=w[w.site.isin(sites[19:])]
 if mode=='east_removed':w=w[w.site.isin(sites[:-19])]
 if mode=='spatial':w=w[w.site.isin(sites[::2] if split=='odd' else sites[1::2])]
 if mode=='clean':w=w[w.sample_id!='F45PRr3']
 q=measures(w)
 if mode=='primary':
  orig=pd.read_table('../flags/'+split+'/q4_species_pref.tsv').set_index('mag')
  assert np.allclose(q.loc[orig.index,orig.columns],orig,equal_nan=True)
 return q
def contrast(q,k,mode):
 z=tax.copy()
 z['depth']=q[k+'_all_n'+('site' if k=='km' else '')]
 z['trait']=q[k+'_all']
 if mode=='genus':
  z['cl']=z.canonical_gtdb_r232_classification.str.split(';').str[5]
  z=z[z.cl.str.len()>3]
 if mode=='clean':z=z[~z.index.isin(open('../flags/mag_exclusion_union.txt').read().split())]
 z=z[z.depth>=10][['m','cl','trait']+fields].dropna()
 z['fold']=pd.factorize(z.cl)[0]
 sums=','.join(f"avg({c}) filter(link)-avg({c}) filter(not link) as {c}" for c in fields+['trait'])
 cut=2 if mode=="three" else 0
 oriented=mode=='direction'
 return z,db.sql(f"""with w as (select x,y,cl,dir>=0 as link,{'greatest(dir,1)' if oriented else '0'} as orient,z.* exclude(m,cl),dir
 from 'raw/both.parquet' join z using(m) {'where dir!=0' if oriented else ''}),
 sample as ({'select * from w where dir!=2 union all select * replace(2 as orient) from w where dir!=1' if oriented else 'select * from w'})
 select x,y,orient,cl,{sums},countif(link) n1,countif(not link) n0 from sample group by x,y,orient,cl having countif(link)>{cut} and countif(not link)>{cut}""").df()
def predict(q0,q1,k,mode):
 z,tr=contrast(q0,k,mode);_,te=contrast(q1,k,mode)
 keys=['x','y','orient'];cols=fields+['trait']
 if tr.empty or te.empty:return
 st=tr.groupby(keys)[cols].sum().join(tr.groupby(keys).size().rename('n'))
 b=te.merge(st.reset_index(),on=keys,suffixes=('','_all')).merge(tr[keys+['cl']+cols+['n1']],on=keys+['cl'],how='left',suffixes=('','_own'))
 b['nt']=b.n-b.n1_own.notna().astype(int)
 b=b[b.nt>=3].copy()
 if not len(b):return
 # Within-lineage least squares excluding the evaluation family, including for nuisance fitting.
 X=z[cols]-z.groupby('cl')[cols].transform('mean')
 Y=X.values.T@X.values
 code=tr.groupby(keys).ngroup().values
 arr=tr[cols].values
 b['null']=0.;b['shift']=0.
 for cl,g in b.groupby('cl'):
  D=X[z.cl==cl].values
  G=Y-D.T@D
  w=np.r_[-np.linalg.lstsq(G[:-1,:-1],G[:-1,-1],rcond=None)[0],1.]
  use=tr.cl.values!=cl
  i=code[use]
  obs=arr[use]@w
  num=np.bincount(i)[i]-1
  valid=num>=3
  if valid.any():
   pred=(np.bincount(i,weights=obs)[i]-obs)[valid]/num[valid]
   slope=np.clip((pred@obs[valid])/(pred@pred),0.,1.)
  else:slope=0.
  b.loc[g.index,'weight']=slope
  b.loc[g.index,'null']=g[cols].values@w
  b.loc[g.index,'shift']=(g[[c+'_all' for c in cols]].values-g[[c+'_own' for c in cols]].fillna(0).values)@w/g.nt.values
 b['order']=b.null-b['shift']
 b['scaled']=b.null-b.weight*b['shift']
 b['agree']=b.null*b['shift']>0
 b['id']=b.groupby(keys).ngroup()
 b.to_csv(f'results/{mode}_{k}.tsv.gz',index=False,sep='\t',float_format='%.10g')
 loss=b.assign(null=b.null**2,order=b.order**2,scaled=b.scaled**2).groupby('cl')[['null','order','agree','scaled']].mean()
 rng=np.random.default_rng(18012)
 t=loss.values[rng.integers(len(loss),size=(5000,len(loss)))].mean(axis=1)
 gain=1-loss.order.mean()/loss.null.mean()
 lo,hi=np.quantile(1-t[:,1]/t[:,0],[.025,.975])
 return [mode,k,b.id.nunique(),len(b),len(loss),loss.agree.mean(),gain,lo,hi,1-loss.scaled.mean()/loss.null.mean(),*np.quantile(1-t[:,3]/t[:,0],[.025,.975])]
rows=[]
modes=['primary','direction','spatial','west_removed','east_removed','three','genus','clean','nodepth']
for mode in sys.argv[1:] or modes:
 fields=fields[:6]+([] if mode in modes[5:] else ['depth'])
 q=[make(mode,j) for j in ('odd','even')]
 for k in ['RS','RD','DS','km']:
  row=predict(*q,k,mode);print(row,flush=True)
  if row:rows.append(row)
pd.DataFrame(rows,columns='mode outcome pairs tests clades agreement gain low high scaled lower upper'.split()).to_csv('results/sensitivity.tsv' if sys.argv[1:] else 'results/prediction.tsv',sep='\t',index=False)
