"""Refit exposure-carrier associations with observed-site and spatial controls."""
import argparse
import gzip
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats

from qaidam import bh

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parents[1]
UPSTREAM = REVIEW / 'sorting_draft'
INPUTS = UPSTREAM / 'inputs'
FROZEN = UPSTREAM / 'results'
OUT = HERE / 'results'
AXES = ['pH', 'field_temperature_C', 'mean_air_temperature_C',
        'mean_relative_humidity_pct']
PRIMARY = AXES[:2]


def read(path, **kw):
    return pd.read_csv(path, sep='\t', **kw)


def load():
    design = read(INPUTS / 'design.tsv').query('included == True').copy()
    joined = read(FROZEN / 'environment/joined_exposure.tsv')
    cols = ['sample_id', *AXES]
    design = design.merge(joined[cols], on='sample_id', validate='one_to_one')
    assert len(design) == len(joined) == 546
    sites = design.groupby('site').transect_km.mean().sort_values().index
    design['block'] = design.site.map({s: j // 10 for j, s in enumerate(sites)})
    genome = read(INPUTS / 'mag_index.tsv').sort_values('mag_index')
    excluded = set((INPUTS / 'excluded_genomes.txt').read_text().split())
    keep = ~genome.mag_id.isin(excluded)
    abundance = sparse.load_npz(INPUTS / 'sample_by_mag_coverm_relative_abundance.npz').tocsr()
    abundance = abundance[design.sample_index.astype(int).to_numpy()][:, keep.to_numpy()].toarray()
    abundance = abundance.astype(np.float64, copy=False)
    assert np.all(abundance.sum(1) > 0)
    abundance /= abundance.sum(1, keepdims=True)
    return design, genome.loc[keep, 'mag_id'].tolist(), abundance


def membership(genomes, selected=None, minimum=20):
    index = {name: j for j, name in enumerate(genomes)}
    families = []
    rows = []
    cols = []
    with gzip.open(INPUTS / 'og_by_species.tsv.gz', 'rt') as handle:
        for line in handle:
            family, _, ids = line.rstrip('\n').split('\t')
            if selected is not None and family not in selected:
                continue
            carriers = [index[g] for g in ids.split(',') if g in index]
            if len(carriers) < minimum:
                continue
            rows.extend(carriers)
            cols.extend([len(families)] * len(carriers))
            families.append(family)
    matrix = sparse.csc_matrix((np.ones(len(rows)), (rows, cols)),
                              shape=(len(genomes), len(families)))
    assert np.all(matrix.data == 1)
    return np.array(families), matrix


def geo_basis(km, knots):
    """Natural cubic regression spline with linear tails and fixed km knots."""
    x = np.asarray(km, float) / 1000
    k = np.asarray(knots, float) / 1000
    D = (np.maximum(x[:, None] - k, 0.)**3
         - np.maximum(x[:, None] - k[-1], 0.)**3)[:, :-1] / (k[-1] - k[:-1])
    return np.column_stack([x, D[:, :-1] - D[:, -1, None]])


def covariates(d, knots=None, block_fe=False):
    dummy = pd.get_dummies(d[['trip', 'compartment', 'extraction_kit']].fillna('missing'),
                           drop_first=True, dtype=float)
    km = d.transect_km.to_numpy() / 1000
    geo = np.column_stack([km, km**2]) if knots is None else geo_basis(km * 1000, knots)
    x = np.column_stack([np.ones(len(d)), dummy, np.log1p(d.post_qc_reads.fillna(0)), geo])
    if block_fe:
        x = np.column_stack([x, pd.get_dummies(d.block, drop_first=True, dtype=float)])
    return x


def basis(c):
    u, s, _ = np.linalg.svd(c, full_matrices=False)
    return u[:, s > s[0] * 1e-10]


def weights(d):
    w = 1 / d.groupby('site').site.transform('size').to_numpy(float)
    np.testing.assert_allclose(pd.Series(w, index=d.index).groupby(d.site).sum(), 1)
    return w


class SpatialFit:
    def __init__(self, value, covars, weight, blocks):
        self.w = np.sqrt(weight)
        self.block = blocks
        self.groups = np.unique(blocks)
        self.c = covars
        self.q = basis(covars * self.w[:, None])
        x = value * self.w
        self.xr = x - self.q @ (self.q.T @ x)
        self.den = self.xr @ self.xr
        self.df = len(self.groups) - 1
        self.cr1 = len(self.groups) / self.df * (len(x) - 1) / (len(x) - self.q.shape[1] - 1)
        self.crit = stats.t.ppf(.975, self.df)
        self.design = np.column_stack([covars, value])
        self.residual = self.xr / self.w
        self.residual_fraction = self.den / np.sum(weight * (value - np.average(value, weights=weight))**2)

    def test(self, y):
        yw = y * self.w[:, None]
        yr = yw - self.q @ (self.q.T @ yw)
        slope = (self.xr @ yr) / self.den
        re = yr - np.outer(self.xr, slope)
        score = np.stack([self.xr[self.block == b] @ re[self.block == b] for b in self.groups])
        se = np.sqrt(self.cr1 * (score**2).sum(0)) / np.sqrt(self.den**2)
        valid = (se > 1e-12) & (np.sum(yr**2, axis=0) > 1e-14)
        p = np.full(y.shape[1], np.nan)
        p[valid] = 2 * stats.t.sf(np.abs(slope[valid] / se[valid]), self.df)
        return slope, slope - self.crit * se, slope + self.crit * se, p

    def predict(self, y, d):
        db = []
        coef = []
        for b in self.groups:
            train = self.block != b
            test = ~train
            w = self.w[train, None]
            train_km = d.iloc[train].groupby('site').transect_km.mean().to_numpy()
            train_knots = np.quantile(train_km, [0, .2, .4, .6, .8, 1])
            c_train = covariates(d, train_knots)
            design = np.column_stack([c_train, self.design[:, -1]])
            null = np.linalg.pinv(c_train[train] * w) @ (y[train] * w)
            alternative = np.linalg.pinv(design[train] * w) @ (y[train] * w)
            e0 = (y[test] - c_train[test] @ null)**2
            e1 = (y[test] - design[test] @ alternative)**2
            db.append(np.average(e0 - e1, weights=self.w[test]**2, axis=0))
            coef.append(alternative[-1])
        return np.stack(db), np.stack(coef)


def exposure_summary(d, knots):
    rows = []
    for axis in AXES:
        obs = d.loc[d[axis].notna()]
        w = weights(obs)
        old_w = 1 / d.groupby('site').site.transform('size')
        sum_w = old_w.loc[obs.index].groupby(obs.site).sum()
        vals = obs[axis].to_numpy()
        configs = [
            ('archived_weights_quadratic', covariates(d)[d[axis].notna()], old_w.loc[obs.index].to_numpy()),
            ('equal_site_quadratic', covariates(d)[d[axis].notna()], w),
            ('equal_site_spline', covariates(d, knots)[d[axis].notna()], w),
            ('equal_site_spline_block_fe', covariates(d, knots, block_fe=True)[d[axis].notna()], w),
        ]
        for name, covars, weight in configs:
            fs = SpatialFit(vals, covars, weight, obs.block.to_numpy())
            rows.append(dict(axis=axis, model=name, specimens=len(obs), sites=obs.site.nunique(),
                             min_site_weight=sum_w.min() if name.startswith('archived') else 1.,
                             max_site_weight=sum_w.max() if name.startswith('archived') else 1.,
                             exposure_min=vals.min(), exposure_max=vals.max(),
                             residual_variance_fraction=fs.residual_fraction,
                             residual_lag1=site_lag_one(obs, fs.residual)))
    return pd.DataFrame(rows)


def site_lag_one(d, resid):
    x = d.assign(resid=resid).groupby('site')[['resid', 'transect_km']].mean()
    z = x.sort_values('transect_km').resid.to_numpy()
    return np.corrcoef(z[:-1], z[1:])[0, 1]


def preferences(d, a, ax, val, name, genomes):
    w = weights(d)
    denom = a.T @ w
    x = (a.T @ (w * val)) / np.maximum(denom, 1e-12)
    sites = pd.get_dummies(d.site).to_numpy(float)
    n = ((sites.T @ a) > 0).sum(0)
    x[n < 10] = np.nan
    return pd.DataFrame(dict(mag=genomes, axis=ax, model=name, preference=x, sites=n))


def scan(d, a, fam, matrix, frozen, knots, catalogue):
    all_results = []
    for axis in PRIMARY:
        mask = d[axis].notna().to_numpy()
        obs = d.loc[mask]
        w = weights(obs)
        models = {'spline': SpatialFit(obs[axis].to_numpy(), covariates(d, knots)[mask],
                                      w, obs.block.to_numpy()),
                  'spline_block_fe': SpatialFit(obs[axis].to_numpy(),
                                               covariates(d, knots, block_fe=True)[mask],
                                               w, obs.block.to_numpy())}
        results = {m: [] for m in models}
        for start in range(0, len(fam), 3000):
            end = min(start + 3000, len(fam))
            y = (matrix[:, start:end].T @ a[mask].T).T
            for name, fit in models.items():
                b, lo, hi, p = fit.test(y)
                results[name].append(pd.DataFrame(dict(axis=axis, model=name,
                    family=fam[start:end], slope=b, ci_low=lo, ci_high=hi, p=p)))
        all_results.extend(pd.concat(v, ignore_index=True) for v in results.values())
        eligible = np.isin(fam, list(frozen))
        y = (matrix[:, eligible].T @ a[mask].T).T
        delta, coef = models['spline'].predict(y, obs)
        draws = np.random.default_rng(20261216).integers(0, len(delta), size=(5000, len(delta)))
        bounds = np.quantile(delta[draws].mean(1), [.025, .975], axis=0)
        pd.DataFrame(dict(family=fam[eligible], block_mse_improvement=delta.mean(0),
                          block_improvement_ci_low=bounds[0], block_improvement_ci_high=bounds[1],
                          positive_blocks=(delta > 0).sum(0),
                          positive_slopes=(coef > 0).sum(0))).to_csv(
            OUT / f'{axis}_stable_marker_spatial_prediction.tsv', sep='\t', index=False)
    results = pd.concat(all_results, ignore_index=True)
    results['stable_marker'] = results.family.isin(frozen)
    for name, data in results.groupby('model'):
        results.loc[data.index, 'q_screened_families_joint_axes'] = bh(
            data.p, planned=len(fam) * len(PRIMARY))
        results.loc[data.index, 'q_full_catalogue_joint_axes'] = bh(
            data.p, planned=catalogue * len(PRIMARY))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--preferences-only', action='store_true')
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    d, genomes, a = load()
    km = d.groupby('site').transect_km.mean()
    knots = np.quantile(km, [0, .2, .4, .6, .8, 1])
    expos = exposure_summary(d, knots)
    expos.to_csv(OUT / 'exposure_design_summary.tsv', sep='\t', index=False)
    print(expos.to_string(index=False), flush=True)
    prefs = []
    for axis in AXES:
        mask = d[axis].notna().to_numpy()
        obs = d.loc[mask]
        y = obs[axis].to_numpy()
        w = weights(obs)
        fs = SpatialFit(y, covariates(d, knots)[mask], w, obs.block.to_numpy())
        prefs.extend([preferences(obs, a[mask], axis, y, 'raw', genomes),
                      preferences(obs, a[mask], axis, fs.residual, 'spline_residual', genomes)])
    pd.concat(prefs, ignore_index=True).to_csv(OUT / 'species_preferences.tsv.gz', sep='\t', index=False)
    if args.preferences_only:
        return
    fam, present = membership(genomes)
    frozen = set(read(FROZEN / 'shortlist/shortlist_stable_three_test.tsv').family)
    catalogue = int(read(INPUTS / 'catalogue_counts.tsv', header=None, index_col=0).loc['families', 1])
    print(f'{len(genomes)} genomes, {len(fam)} eligible catalogue families, '
          f'{len(frozen)} stable marker families', flush=True)
    res = scan(d, a, fam, present, frozen, knots, catalogue)
    res.to_csv(OUT / 'environment_family_spatial_scan.tsv.gz', sep='\t', index=False)
    report = []
    for (model, axis), z in res.groupby(['model', 'axis']):
        report.append(dict(model=model, axis=axis, tested=z.p.notna().sum(),
            raw_p_lt_05=z.p.lt(.05).sum(),
            screened_families_q_lt_05=z.q_screened_families_joint_axes.lt(.05).sum(),
            full_catalogue_q_lt_05=z.q_full_catalogue_joint_axes.lt(.05).sum(),
            stable_raw_p_lt_05=(z.p.lt(.05) & z.stable_marker).sum(),
            stable_screened_q_lt_05=(z.q_screened_families_joint_axes.lt(.05) & z.stable_marker).sum(),
            min_q_screened=z.q_screened_families_joint_axes.min(),
            min_q_full_catalogue=z.q_full_catalogue_joint_axes.min()))
    summary = pd.DataFrame(report)
    summary.to_csv(OUT / 'environment_family_spatial_summary.tsv', sep='\t', index=False)
    print(summary.to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
