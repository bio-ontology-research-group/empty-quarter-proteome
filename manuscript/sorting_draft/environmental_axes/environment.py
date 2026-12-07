"""Measured pH/temperature analysis and drop-in conductivity branch.
--ec table.tsv requires specimen_id,conductivity_ds_m_25c. --proxy tests exactly
that path with longitude-derived positive values; proxy outputs are never findings.
"""
import argparse, sys, os, numpy as np, pandas as pd
from scipy import sparse, stats
from common import *
require_slurm(); a=argparse.ArgumentParser();a.add_argument('--ec');a.add_argument('--proxy',action='store_true');a.add_argument('--boot',type=int,default=200);a=a.parse_args()
print('Environment start',flush=True)
label='proxy_NOT_FINDINGS' if a.proxy else ('conductivity' if a.ec else 'environment')
o=W/'results'/label;o.mkdir(exist_ok=True,parents=True)
d=read('design.tsv');d=d[d.included.astype(str).str.lower().eq('true')].copy(); mi=read('mag_index.tsv').sort_values('mag_index'); mags=mi.mag_id.tolist()
A=sparse.load_npz(I/'sample_by_mag_coverm_relative_abundance.npz').tocsr()[d.sample_index.astype(int)]
exclude=set((I/'excluded_genomes.txt').read_text().split());keep=np.array([m not in exclude for m in mags]);A=A[:,keep];mags=list(np.array(mags)[keep]);A=A.toarray();A/=np.maximum(A.sum(1,keepdims=True),1e-12)
p= pd.read_csv(W/'metadata/ph_accepted_measurements.tsv',sep='\t'); p=p[p.ecology_eligible.astype(str).str.lower().eq('true')].groupby('sample_id').ph_value.mean();d['pH']=d.sample_id.map(p)
t=pd.read_csv(W/'metadata/environmental_measurements_curated.tsv',sep='\t');t['trip']=t.expedition.str.extract(r'(\d+)').astype(float); t['site']=pd.to_numeric(t.site,errors='coerce');t=t[t.record_role.eq('primary_transect_site')];t=t.groupby(['trip','site']).temperature_c.mean();d['trip_num']=d.trip.str.extract(r'(\d+)').astype(float);d['field_temperature_C']=[t.get((r.trip_num,r.site),np.nan) for r in d.itertuples()]
climate=pd.read_csv(W/'metadata/climate_site_summary.tsv',sep='\t').set_index('site')
d['mean_air_temperature_C']=d.site.map(climate.mean_air_temperature_c)
d['mean_relative_humidity_pct']=d.site.map(climate.mean_relative_humidity_pct)
if a.proxy:
    ec=pd.DataFrame({'specimen_id':d.sample_id,'conductivity_ds_m_25c':np.exp((d.transect_km-d.transect_km.mean())/500)})
    ec.to_csv(o/'proxy_input.tsv',sep='\t',index=False)
elif a.ec: ec=pd.read_csv(a.ec,sep='\t')
if a.ec or a.proxy:
    if not {'specimen_id','conductivity_ds_m_25c'}<=set(ec):raise ValueError('Need specimen_id and conductivity_ds_m_25c')
    if ec.specimen_id.duplicated().any():raise ValueError('Resolve replicate conductivity measurements before joining')
    if (pd.to_numeric(ec.conductivity_ds_m_25c,errors='coerce')<=0).any():raise ValueError('Conductivity must be positive; supply censoring limits separately')
    ec=ec.set_index('specimen_id').conductivity_ds_m_25c
    if not set(ec.index)&set(d.sample_id):raise ValueError('No matching specimen identifiers')
    d['log_conductivity']=np.log(d.sample_id.map(ec));axes=['log_conductivity']
else:axes=['pH','mean_air_temperature_C','mean_relative_humidity_pct','field_temperature_C']
print('Exposure joined',flush=True)
markers=read('shortlist/shortlist_stable_three_test.tsv',True).drop_duplicates('family');X,fn,_=membership(set(markers.family),mags);X=X.toarray();score=A@X
# Exposure estimates use equal site weighting, adjusting campaign, compartment,
# extraction kit and log depth; spatial adjustment is explicit in the residual axis.
km=d.transect_km.to_numpy(float)/1000
C=pd.get_dummies(d[['trip','compartment','extraction_kit']].fillna('missing'),drop_first=True,dtype=float).to_numpy();C=np.column_stack([np.ones(len(d)),C,np.log1p(d.post_qc_reads.fillna(0)),km,km**2]);C[:,1:]=(C[:,1:]-C[:,1:].mean(0))/np.maximum(C[:,1:].std(0),1e-9)
site_weights=1/d.groupby('site').sample_id.transform('size').to_numpy();sites=d.groupby('site').transect_km.mean().sort_values().index.to_numpy();blocks=[set(sites[j:j+10]) for j in range(0,len(sites),10)]; rng=np.random.default_rng(20261205);rows=[];prefs=[]
for axis in axes:
    print('Axis',axis,flush=True)
    v=d[axis].to_numpy(float); ok=np.isfinite(v);nv=ok.sum()
    if nv<30:rows.append({'axis':axis,'status':'insufficient exposure coverage','n_specimens':nv});continue
    w=site_weights[ok];cc=C[ok];vv=v[ok];ss=score[ok]; beta=np.linalg.lstsq(cc*np.sqrt(w[:,None]),vv*np.sqrt(w),rcond=None)[0];vr=vv-cc@beta
    overlap=float(np.average(vr**2,weights=w)/np.average((vv-np.average(vv,weights=w))**2,weights=w))
    for kind,ex in [('raw',vv),('residual_geography',vr)]:
        weights=A[ok]*site_weights[ok,None];pref=weights.T@ex/np.maximum(weights.sum(0),1e-12)
        nsite=np.array([len(set(d.site.to_numpy()[ok][A[ok,j]>0])) for j in range(A.shape[1])]);pref[nsite<10]=np.nan
        prefs.append(pd.DataFrame({'mag':mags,'axis':axis+'_'+kind,'preference':pref,'sites':nsite}))
    # Fit all frozen families together; site resamples are shared across families.
    allsites=d.site.to_numpy()[ok];us=np.unique(allsites);zz=np.column_stack([cc,vv]);bs=[]
    yr=ss-cc@np.linalg.lstsq(cc*np.sqrt(w[:,None]),ss*np.sqrt(w[:,None]),rcond=None)[0]
    slopes=np.sum(w[:,None]*vr[:,None]*yr,axis=0)/max(np.sum(w*vr*vr),1e-12)
    for _ in range(a.boot):
        chosen=rng.choice(us,len(us));ww=w*np.array([np.sum(chosen==site) for site in allsites]);bs.append(np.linalg.lstsq(zz*np.sqrt(ww[:,None]),ss*np.sqrt(ww[:,None]),rcond=None)[0][-1])
    bounds=np.quantile(bs,[.025,.975],axis=0);deltas=[];signs=[]
    for block in blocks:
        test=np.array([site in block for site in allsites]);train=~test
        if train.sum()<=cc.shape[1]+3 or test.sum()<2:continue
        sw=np.sqrt(w[train,None]);b0=np.linalg.lstsq(cc[train]*sw,ss[train]*sw,rcond=None)[0];b1=np.linalg.lstsq(zz[train]*sw,ss[train]*sw,rcond=None)[0]
        e0=np.average((ss[test]-cc[test]@b0)**2,weights=w[test],axis=0);e1=np.average((ss[test]-zz[test]@b1)**2,weights=w[test],axis=0);deltas.append(e0-e1);signs.append(np.sign(b1[-1]))
    delta=np.array(deltas);db=np.quantile(delta[rng.integers(0,len(delta),(2000,len(delta)))].mean(1),[.025,.975],axis=0)
    for j,f in enumerate(fn):
        slope=slopes[j];lo,hi=bounds[:,j]
        if overlap<.05:slope=lo=hi=np.nan
        rows.append(dict(axis=axis,family=f,n_specimens=nv,n_sites=len(us),adjusted_carrier_fraction_slope=slope,ci_low=lo,ci_high=hi,residual_exposure_fraction=overlap,block_mse_improvement=delta[:,j].mean(),block_improvement_ci_low=db[0,j],block_improvement_ci_high=db[1,j],block_sign_support=np.mean(np.array(signs)[:,j]==np.sign(slope)),status='not identifiable' if overlap<.05 else 'exploratory',proxy=a.proxy))
res=pd.DataFrame(rows);res.to_csv(o/'module_effects.tsv',sep='\t',index=False);pd.concat(prefs).to_csv(o/'species_preferences.tsv',sep='\t',index=False)
d[['sample_id','site','trip','pH','field_temperature_C','mean_air_temperature_C','mean_relative_humidity_pct']+(['log_conductivity'] if a.ec or a.proxy else [])].to_csv(o/'joined_exposure.tsv',sep='\t',index=False)
# Same frozen candidates can be fed through the existing three-test engine via km slot.
for frame in prefs:
    axis=frame.axis.iloc[0];idir=o/axis;idir.mkdir(exist_ok=True)
    for name in ['genome_traits.tsv','taxonomy_r232.tsv','bac120.tree','ar53.tree']:
        target=idir/name
        if not target.exists():target.symlink_to(I/name)
    pp=read('q4_species_pref.tsv');q=frame.set_index('mag');pp['km_all']=pp.mag.map(q.preference);pp['km_all_nsite']=pp.mag.map(q.sites)
    for col in ['RS_all','RD_all','DS_all']:pp[col]=pp.km_all
    for col in ['RS_all_n','RD_all_n','DS_all_n']:pp[col]=pp.km_all_nsite
    pp.loc[pp.mag.isin(exclude),['RS_all','RD_all','DS_all','km_all']]=np.nan
    pp.to_csv(idir/'q4_species_pref.tsv',sep='\t',index=False)
    with gzip.open(idir/'og_by_species.tsv.gz','wt') as out:
        for line in gzip.open(I/'og_by_species.tsv.gz','rt'):
            if line.split('\t',1)[0] in set(fn):out.write(line)
(o/'README.md').write_text('# '+label+'\n\nQuestion: do frozen marker modules track measured exposure beyond geography, campaign, kit and depth?\nData: accepted pH and field temperature; conductivity branch accepts the documented two-column table.\nMethod: site-balanced carrier abundance, covariate adjustment, site bootstrap 95% intervals, contiguous held-out blocks; species preferences prepared for phylogenetic tests.\nResult: see module_effects.tsv for effect sizes and intervals; hypothesis decisions require three-test output and multiple-testing correction.\n'+('PROXY SOFTWARE CHECK ONLY: no biological inference.\n' if a.proxy else 'Exploratory; no conductivity measurement was imputed. Field readings are not mean climate.\n'))
print(res.head().to_string(index=False))
