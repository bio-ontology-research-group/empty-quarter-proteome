"""Run the existing three-test engine on frozen markers and new exposure axes."""
from common import *
import sys,subprocess,time
require_slurm();label=sys.argv[1] if len(sys.argv)>1 else 'environment';o=W/'results'/label
for idir in sorted(p for p in o.iterdir() if p.is_dir() and (p/'q4_species_pref.tsv').exists()):
    if (idir/'ADJUSTED_ROBUST_COMPLETE').exists():continue
    p=pd.read_csv(idir/'q4_species_pref.tsv',sep='\t');vals=p.km_all.to_numpy();n=p.km_all_nsite.to_numpy()
    if np.nanstd(vals)<1e-8:continue
    # SE is computed from variation in site-level exposure weighted by each
    # species' abundance, with 200 resamples of whole sites, never libraries.
    d=read('design.tsv');d=d[d.included.astype(str).str.lower().eq('true')].copy();j=pd.read_csv(o/'joined_exposure.tsv',sep='\t').set_index('sample_id');axis=idir.name.replace('_residual_geography','').replace('_raw','');v=d.sample_id.map(j[axis]).to_numpy(float);ok=np.isfinite(v)
    A=sparse.load_npz(I/'sample_by_mag_coverm_relative_abundance.npz').toarray()[d.sample_index.astype(int)];mi_all=read('mag_index.tsv').sort_values('mag_index');excluded=set((I/'excluded_genomes.txt').read_text().split());A[:,mi_all.mag_id.isin(excluded).to_numpy()]=0;A/=np.maximum(A.sum(1,keepdims=True),1e-12);km=d.transect_km.to_numpy(float)/1000
    C=pd.get_dummies(d[['trip','compartment','extraction_kit']].fillna('missing'),drop_first=True,dtype=float).to_numpy();C=np.column_stack([np.ones(len(d)),C,np.log1p(d.post_qc_reads.fillna(0)),km,km**2]);C[:,1:]=(C[:,1:]-C[:,1:].mean(0))/np.maximum(C[:,1:].std(0),1e-9);w=1/d.groupby('site').sample_id.transform('size').to_numpy()
    if idir.name.endswith('residual_geography'):v[ok]-=C[ok]@np.linalg.lstsq(C[ok]*np.sqrt(w[ok,None]),v[ok]*np.sqrt(w[ok]),rcond=None)[0]
    sites=np.unique(d.site[ok]);weights=np.array([np.sum(A[ok][d.site.to_numpy()[ok]==s]*w[ok][d.site.to_numpy()[ok]==s,None],axis=0) for s in sites]);num=np.array([np.sum(A[ok][d.site.to_numpy()[ok]==s]*w[ok][d.site.to_numpy()[ok]==s,None]*v[ok][d.site.to_numpy()[ok]==s,None],axis=0) for s in sites]);rng=np.random.default_rng(20261205);bs=[]
    for _ in range(200):
        idx=rng.integers(0,len(sites),len(sites));bs.append(num[idx].sum(0)/np.maximum(weights[idx].sum(0),1e-12))
    se=np.std(bs,axis=0,ddof=1);mi=read('mag_index.tsv').sort_values('mag_index');semap=dict(zip(mi.mag_id,se));ss=pd.DataFrame({'mag':p.mag});
    for k in ['RS','RD','DS','km']:ss['se_'+k]=p.mag.map(semap)
    ss.to_csv(idir/'se.tsv',sep='\t',index=False)
    # Copy only this derived trait table, never mutate symlinked canonical data.
    traits=read('genome_traits.tsv');traits['log_dt']=np.log(traits.doubling_time_h);(idir/'genome_traits.tsv').unlink();traits.to_csv(idir/'genome_traits.tsv',sep='\t',index=False)
    bad=set(traits.loc[~np.isfinite(traits.log_dt),'mag']);p.loc[p.mag.isin(bad),['RS_all','RD_all','DS_all','km_all']]=np.nan;p.to_csv(idir/'q4_species_pref.tsv',sep='\t',index=False)
    tasks=[('habitat_markers.py',[str(idir),str(idir/'screen'),'--cov','completeness,contamination,size,log_dt','--cov-both','--perm','0','--splits','0']),('sens_tree_markers_cov.py',[str(idir),str(I/'bac120.tree'),str(I/'ar53.tree'),str(idir/'screen.tsv.gz'),str(idir/'tree')]),('environment_robust.py',[str(idir),str(idir/'robust'),'--vars','km','--se',str(idir/'se.tsv'),'--ashr','--workers','8','--nperm','1000'])]
    for script,args in tasks:
        with open(idir/(script+'.log'),'w') as log:subprocess.run([sys.executable,str(W/('code' if script=='environment_robust.py' else 'upstream')/script)]+args,stdout=log,stderr=subprocess.STDOUT,check=True,env={**os.environ,'TREE_COVS':'completeness,contamination,size,log_dt'})
    (idir/'ADJUSTED_ROBUST_COMPLETE').touch()
    print('Completed adjusted three tests',idir.name,flush=True)
