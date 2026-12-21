"""Descriptive coverage comparison conditional on the observed disjoint design."""
from pathlib import Path
import numpy as np
import pandas as pd
root = Path(__file__).resolve().parent
def read(name):
    return pd.read_table(root/name, float_precision='round_trip')

traits = read('traits.tsv.gz').set_index('genome')
sites = read('training-sites.tsv.gz').set_index('genome').loc[traits.index]
families = read('families.tsv.gz').set_index('family').members
strata = pd.factorize(traits.stratum)[0]
cov = traits[['completeness','contamination','size']].values
signs = read('predictions.tsv').set_index(['region','key','family']).hit
data = read('disjoint.tsv').dropna(subset=['new_species'])
rng = np.random.default_rng(20261221)
draws = 500
rows = []
for region, frame in data.groupby('region',sort=True):
    ranks = rng.random((draws,len(traits)))
    slopes = []
    for row in frame.itertuples():
        name = row.key + region
        y = traits[name+'0'].values
        pool = np.isfinite(y)
        keep = pool & (sites[name].values < 10)
        carrier = traits.index.isin(families[row.family].split(','))
        direction = signs[region,row.key,row.discovery]
        cells = 2*strata + carrier
        parts = []
        for cell in np.unique(cells[keep]):
            ids = np.flatnonzero(pool & (cells==cell))
            actual = ids[keep[ids]]
            n = len(actual)
            sample = ids[np.argsort(ranks[:,ids],axis=1)[:,:n]]
            parts.append(np.vstack([actual,sample]))
        idx = np.hstack(parts)
        assert np.array_equal(np.sort(idx[0]),np.flatnonzero(keep))
        assert np.all(cells[idx] == cells[idx[0]])
        group = strata[idx[0]]
        start = np.r_[0,np.flatnonzero(np.diff(group))+1]
        sizes = np.diff(np.r_[start,len(group)])
        v = np.column_stack([carrier,cov,y])[idx]
        means = np.add.reduceat(v,start,axis=1)/sizes[None,:,None]
        v -= np.repeat(means,sizes,axis=1)
        gram = v.transpose(0,2,1) @ v
        beta = np.linalg.solve(gram[:,:4,:4],gram[:,:4,4:])[:,0,0]*direction
        np.testing.assert_allclose(beta[0],row.new_species,atol=1e-8)
        # Cross-check first sampled fit with explicit stratum indicators.
        model = np.column_stack([carrier[idx[1]],cov[idx[1]],group[:,None]==np.unique(group)])
        check = np.linalg.lstsq(model,y[idx[1]],rcond=None)[0][0]*direction
        np.testing.assert_allclose(beta[1],check,atol=1e-8)
        slopes.append(beta)
    values = np.array(slopes)
    paired = frame.duplicated(['key','discovery'],keep=False)
    for label, mask in [('all',frame.hit),('paired',paired & frame.hit),('comparison',paired & ~frame.hit)]:
        a = values[mask]
        for metric, stat in [('same_direction',(a>0).sum(axis=0)),('median_slope',np.median(a,axis=0))]:
            rows.append([region,label,len(a),metric,stat[0],*np.quantile(stat[1:],[.025,.5,.975])])
out = pd.DataFrame(rows,columns='region set n metric disjoint low median high'.split())
print(out.to_string(index=False))
out.to_csv(root/'coverage.tsv',sep='\t',index=False,float_format='%.8g')
np.testing.assert_allclose(out.query("set=='all' and metric=='median_slope'")[['disjoint','median']],
                           [[.143990,.297423],[.114371,.216757]],atol=1e-6)
