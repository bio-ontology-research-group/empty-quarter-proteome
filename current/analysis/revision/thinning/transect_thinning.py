#!/usr/bin/env python3
"""Match transect sampling effort and test a campaign/kit-adjusted geographic preference."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
from itertools import product
import multiprocessing as mp
from pathlib import Path
import sys
from types import SimpleNamespace

from Bio import Phylo
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import false_discovery_control, t as tdist

HERE = Path(__file__).resolve().parent
DEFAULT_REVIEW = HERE.parents[1]
MODES = ('random_sites', 'same_sites_and_counts')
LAMBDAS = (1., .95, .9, .8, .7, .5, .3)
SEED_BASE = 202612160
COV = ('completeness', 'contamination', 'size')


def read(path, **kw):
    return pd.read_table(path, low_memory=False, **kw)


def load(study, revision):
    inputs = study / 'inputs'
    screen = (study / 'habitat_markers.py').read_text()
    model = {'a': SimpleNamespace(d=inputs, stratum='family', cov_both=True),
             'np': np, 'pd': pd, 'sp': sparse, 'sys': sys}
    exec(screen[screen.index('T = pd.read_csv'):screen.index('rows, cols, ogs')], model)
    exec(screen[screen.index('def test('):screen.index('res = pd.DataFrame')], model)
    source = (study / 'tree_markers.py').read_text()
    code = source[source.index('def contrasts('):source.index('def bh(')]
    dense = ('    n = len(tips); M = np.zeros((len(C), n), dtype=np.float32)\n'
             '    for i, row in enumerate(C):\n'
             '        M[i, list(row.keys())] = list(row.values())')
    sparse_rows = ('    indices = [j for row in C for j in row]\n'
                   '    data = np.fromiter((v for row in C for v in row.values()), dtype=np.float32)\n'
                   '    ptr = np.cumsum([0] + [len(row) for row in C])\n'
                   '    M = sp.csr_matrix((data, indices, ptr), shape=(len(C), len(tips)))\n'
                   '    M.sort_indices()')
    assert code.count(dense) == 1
    exec(code.replace(dense, sparse_rows), model)
    trait = model['T']
    mi = model['mi']
    names, rows, ptr = [], [], [0]
    with gzip.open(inputs / 'og_by_species.tsv.gz', 'rt') as handle:
        for line in handle:
            name, _, carriers = line.rstrip().split('\t')
            selection = sorted(mi[x] for x in carriers.split(',') if x in mi)
            if len(selection) >= 20:
                rows.extend(selection)
                ptr.append(len(rows))
                names.append(name)
    genes = sparse.csc_matrix((np.ones(len(rows), dtype=np.float32), rows, ptr), shape=(len(trait), len(names)))
    trees = [Phylo.read(inputs / name, 'newick') for name in ('bac120.tree', 'ar53.tree')]
    model['trees'] = {lam: [model['transform'](t, lam) for t in trees] for lam in LAMBDAS}
    design = read(inputs / 'design.tsv').query('included == True').reset_index(drop=True)
    manifest = read(revision / 'transect/results/library_audit.tsv')
    assert manifest.sample_id.is_unique and set(design.sample_id) == set(manifest.sample_id)
    design = design[['sample_id', 'sample_index']].merge(manifest, on='sample_id', validate='one_to_one')
    columns = pd.Index(read(inputs / 'mag_index.tsv').mag_id)
    indices = columns.get_indexer(trait.index)
    assert (indices >= 0).all()
    abundance = sparse.load_npz(inputs / 'sample_by_mag_coverm_relative_abundance.npz').tocsr()
    abundance = abundance[design.sample_index.astype(int).to_numpy()][:, indices].toarray().astype(float)
    exclusions = (inputs / 'excluded_genomes.txt').read_text().split()
    abundance[:, trait.index.isin(exclusions)] = 0
    old = read(study / 'results/habitat_marker_candidates.tsv.gz').query('variable == "km"').set_index('family')
    old = old.loc[old.rp_q.lt(.05) & (old.rp_t * old.screen_t).gt(0)].copy()
    subsets = read(revision / 'convergence.tsv').query('variable == "km"').set_index('family')
    old['site_stable'] = old.index.isin(subsets.index[subsets.stable.eq(True)])
    old['jointly_stable'] = old.index.isin(subsets.index[subsets.robust.eq(True)])
    assert len(old) == 381 and old.site_stable.sum() == 119 and old.jointly_stable.sum() == 26
    assert old.index.isin(names).all()
    return model, genes, np.array(names), old, design, abundance


def estimate(rows, adjustments=()):
    """Use a site mean prior to weighting sites by each species' abundance."""
    _, _, _, _, design, abundance = WORK
    selected = design.iloc[rows]
    i, sites = pd.factorize(selected.site, sort=True)
    Z = pd.get_dummies(i, dtype=float).reindex(columns=np.arange(len(sites))).to_numpy()
    weights = 1 / Z.sum(axis=0)[i]
    a = abundance[rows]
    position = selected.transect_km.to_numpy()
    if adjustments:
        factors = pd.get_dummies(selected[list(adjustments)], drop_first=True, dtype=float)
        X = np.column_stack([np.ones(len(selected)), factors])
        sw = np.sqrt(weights)
        coefficients = np.linalg.lstsq(X * sw[:, None], position * sw, rcond=None)[0]
        res = position - X @ coefficients
        den = np.sum(weights * (position - np.average(position, weights=weights)) ** 2)
        residual_fraction = (weights @ res**2) / den
    else:
        residual_fraction = 1.
        res = position
    totals = weights @ a
    value = np.divide((weights * res) @ a, totals, out=np.full(a.shape[1], np.nan), where=totals > 0)
    detections = ((Z.T @ (a > 0)) > 0).sum(axis=0)
    return value, detections, residual_fraction


def draw(mode, seed):
    _, _, _, _, design, _ = WORK
    rng = np.random.default_rng(SEED_BASE + seed)
    complete = design.loc[design.batch_status.eq('complete')]
    batch = design.loc[design.selected]
    if mode == 'same_sites_and_counts':
        quotas = batch.groupby('site').size()
        selected = np.concatenate([rng.choice(complete.index[complete.site.eq(s)], n, replace=False)
                                   for s, n in quotas.items()])
    else:
        sites = rng.choice(complete.site.unique(), batch.site.nunique(), replace=False)
        available = complete.loc[complete.site.isin(sites)]
        starter = np.array([rng.choice(v.index) for _, v in available.groupby('site')])
        additions = rng.choice(available.index.difference(starter), len(batch) - len(starter), replace=False)
        selected = np.concatenate([starter, additions])
    selected = np.sort(selected)
    assert len(np.unique(selected)) == len(batch)
    assert design.iloc[selected].site.nunique() == batch.site.nunique()
    return selected


def fit(pref, detections):
    model, genes, _, _, _, _ = WORK
    trait = model['T']
    ii = np.flatnonzero(np.isfinite(pref) & (detections >= 10) & trait.completeness.notna().to_numpy())
    v = trait[list(COV)].to_numpy()
    g = pd.factorize(trait.stratum.iloc[ii])[0]
    t, df, gs, ng = model['test'](pref[ii], g, v[ii], genes[ii])
    row, col = gs.nonzero()
    j = np.flatnonzero(np.bincount(col[gs.data < ng[row]], minlength=genes.shape[1]) >= 3)
    qs = false_discovery_control(2 * tdist.sf(np.abs(t[j]), df))
    keep = set(trait.index[ii])
    best = None
    for lam, trees in model['trees'].items():
        matrices, dist, tips = zip(*(model['contrasts'](tr, keep, lam) for tr in trees))
        ix = np.concatenate([trait.index.get_indexer(tp) for tp in tips])
        Z = sparse.block_diag(matrices, format='csr')
        y = Z @ pref[ix].astype(np.float32)
        c = Z @ v[ix].astype(np.float32)
        yr = y - c @ np.linalg.lstsq(c, y, rcond=None)[0]
        k = len(yr)
        ll = -.5 * k * np.log(yr @ yr / k) - .5 * np.log(np.concatenate(dist)).sum()
        if best is None or ll > best[0]:
            best = (ll, lam, ix, Z, yr, c)
    _, lam, ix, Z, yr, c = best
    Q, _ = np.linalg.qr(c)
    xa = genes[ix][:, j]
    n = np.asarray(xa.sum(0)).ravel()
    x = (Z @ xa).astype(float)
    projection = x.T @ Q
    ss = np.asarray(x.power(2).sum(0)).ravel() - (projection**2).sum(1)
    xy = x.T @ yr - projection @ (Q.T @ yr)
    r = np.clip(xy / np.sqrt(np.maximum(ss, 1e-12) * (yr @ yr)), -.999999, .999999)
    use = (n >= 5) & (len(ix) - n >= 5) & (ss >= 1e-8)
    df = len(yr) - 4
    tt = r * np.sqrt(df / (1 - r**2))
    tt[~use] = np.nan
    qt = np.full(len(j), np.nan)
    qt[use] = false_discovery_control(2 * tdist.sf(np.abs(tt[use]), df))
    return len(ii), lam, j, t[j], qs, tt, qt


def compute(mode, seed, rows, adjustments=()):
    _, _, names, old, d, _ = WORK
    pref, det, residual_fraction = estimate(rows, adjustments)
    ns, lam, j, t, qs, tt, qt = fit(pref, det)
    significant = (qs < .05) & (qt < .05) & (t * tt > 0)
    individual = pd.DataFrame(dict(family=names[j], screen_t=t, screen_q=qs, tree_t=tt, tree_q=qt,
                                   two_tests=significant)).set_index('family')
    retained = individual.reindex(old.index).copy()
    retained['same_direction'] = (retained.screen_t * old.screen_t > 0) & (retained.tree_t * old.screen_t > 0)
    retained['retained'] = retained.two_tests.fillna(False).astype(bool) & retained.same_direction
    selected = d.iloc[rows]
    summary = dict(mode=mode, seed=seed, libraries=len(rows), sites=selected.site.nunique(),
                   campaigns=selected.trip.nunique(), kits=selected.extraction_kit.nunique(),
                   span_km=selected.transect_km.max()-selected.transect_km.min(),
                   shared_batch_libraries=selected.selected.sum(), eligible_species=ns, tree_lambda=lam,
                   screen_tested=len(j), tree_tested=np.isfinite(tt).sum(), screen_hits=(qs < .05).sum(),
                   tree_hits=(qt < .05).sum(), two_test_hits=significant.sum(),
                   original_retained=retained.retained.sum(), stable_retained=(retained.retained & old.site_stable).sum(),
                   joint_retained=(retained.retained & old.jointly_stable).sum(),
                   original_signs_retained=retained.same_direction.sum(),
                   original_testable=retained[['screen_t','tree_t']].notna().all(axis=1).sum(),
                   residual_distance_variance_fraction=residual_fraction)
    rcols = ['screen_t', 'screen_q', 'tree_t', 'tree_q', 'retained']
    retained = retained[rcols].assign(mode=mode, seed=seed).reset_index()
    current = individual.loc[individual.two_tests].assign(mode=mode, seed=seed).reset_index()
    members = selected[['sample_id', 'site']].assign(mode=mode, seed=seed)
    return summary, retained, current, members


def task(pair):
    mode, seed = pair
    return compute(mode, seed, draw(mode, seed))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--review', type=Path, default=DEFAULT_REVIEW)
    p.add_argument('--out', type=Path, default=HERE / 'transect_thinning')
    p.add_argument('--workers', type=int, default=5, choices=range(1, 6))
    p.add_argument('--draws', type=int, default=100)
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    sys.setrecursionlimit(100000)
    global WORK
    WORK = load(args.review / 'sorting_draft', args.review / 'revision')
    model, _, _, _, design, _ = WORK
    original_pref, original_n, _ = estimate(design.index.to_numpy())
    archived = model['P'].reindex(model['T'].index)
    excluded = set((args.review / 'sorting_draft/inputs/excluded_genomes.txt').read_text().split())
    soil = ~archived.index.isin(excluded)
    np.testing.assert_array_equal(original_n[soil], archived.km_all_nsite.to_numpy()[soil])
    valid = soil & (original_n > 0)
    np.testing.assert_allclose(original_pref[valid], archived.km_all.to_numpy()[valid], atol=.0005, rtol=.0005)
    groups = {'all_libraries': design.index.to_numpy(),
              'complete_libraries': design.index[design.batch_status.eq('complete')].to_numpy(),
              'largest_batch': design.index[design.selected].to_numpy()}
    results = [compute(mode, 0, rows) for mode, rows in groups.items()]
    for mode, covars in [('campaign_adjusted', ('trip',)), ('kit_adjusted', ('extraction_kit',)),
                         ('campaign_kit_adjusted', ('trip', 'extraction_kit'))]:
        results.append(compute(mode, 0, groups['complete_libraries'], covars))
    for s, *_ in results:
        print(s, flush=True)
    batch = results[2][0]
    assert (batch['eligible_species'], batch['two_test_hits'], batch['original_retained'],
            batch['stable_retained'], batch['joint_retained']) == (1618, 172, 84, 59, 26)
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context('fork')) as pool:
        for outcome in pool.map(task, product(MODES, range(1, args.draws + 1))):
            results.append(outcome)
            s, *_ = outcome
            print(s['mode'], s['seed'], s['original_retained'], s['stable_retained'], s['joint_retained'], flush=True)
    summary = pd.DataFrame([s for s, *_ in results])
    summary.to_csv(out / 'counts.tsv', sep='\t', index=False)
    for i, name in [(1, 'original_families'), (2, 'new_calls'), (3, 'sampled_libraries')]:
        pd.concat([outcome[i] for outcome in results], ignore_index=True).to_csv(out / f'{name}.tsv.gz', sep='\t', index=False)
    cols = ['eligible_species', 'two_test_hits', 'original_retained', 'stable_retained', 'joint_retained', 'span_km']
    x = summary.loc[summary.seed.gt(0)].groupby('mode')[cols]
    agg = x.quantile([.025,.5,.975]).rename_axis(index=['mode','quantile'])
    agg.to_csv(out / 'resampling_intervals.tsv', sep='\t')
    print(agg.to_string(), flush=True)
    print('Draws matching or exceeding the batch count', flush=True)
    for mode, g in summary.loc[summary.seed.gt(0)].groupby('mode'):
        print(mode, g[cols].ge(pd.Series(batch)[cols]).sum().to_dict(), flush=True)


if __name__ == '__main__':
    main()
