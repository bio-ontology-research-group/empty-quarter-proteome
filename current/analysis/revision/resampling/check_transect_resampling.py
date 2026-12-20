#!/usr/bin/env python3
"""Repeat primary transect fits with alternate species eligibility during resampling."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import multiprocessing as mp
from pathlib import Path
import sys
from types import SimpleNamespace

from Bio import Phylo
import numpy as np
import pandas as pd
from scipy import sparse as sp
from scipy.stats import false_discovery_control, t as tdist

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1] / 'sorting_draft'
INPUT = STUDY / 'inputs'
sys.setrecursionlimit(100000)
VARS = ('repeat', 'fixed', 'unique')
COV = ('completeness', 'contamination', 'size')


def load_model():
    # Use the published taxonomy strata, screen and transformation without copying their implementations.
    a = SimpleNamespace(d=INPUT, stratum='family', cov_both=True)
    screen = (STUDY / 'habitat_markers.py').read_text()
    model = {'a': a, 'np': np, 'pd': pd, 'sp': sp, 'sys': sys}
    exec(screen[screen.index('T = pd.read_csv'):screen.index('rows, cols, ogs')], model)
    exec(screen[screen.index('def test('):screen.index('res = pd.DataFrame')], model)
    tree = (STUDY / 'tree_markers.py').read_text()
    exec(tree[tree.index('def contrasts('):tree.index('def bh(')], model)
    trait = model['T']
    mi = model['mi']
    names, rows, ptr = [], [], [0]
    with gzip.open(INPUT / 'og_by_species.tsv.gz', 'rt') as handle:
        for line in handle:
            name, _, carriers = line.rstrip().split('\t')
            selection = [mi[x] for x in carriers.split(',') if x in mi]
            if len(selection) >= 20:
                rows.extend(sorted(selection))
                ptr.append(len(rows))
                names.append(name)
    x = sp.csc_matrix((np.ones(len(rows), dtype=np.float32), rows, ptr), shape=(len(trait), len(names)))
    tree_paths = [INPUT / name for name in ('bac120.tree', 'ar53.tree')]
    trees = [Phylo.read(p, 'newick') for p in tree_paths]
    z = np.load(INPUT / 'sample_by_mag_coverm_relative_abundance.npz', allow_pickle=True)
    abundance = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape'])).toarray()
    columns = pd.read_table(INPUT / 'mag_index.tsv').mag_id
    indices = pd.Index(columns).get_indexer(trait.index)
    assert np.all(indices >= 0)
    abundance = abundance[:, indices]
    d = pd.read_table(INPUT / 'design.tsv', low_memory=False)
    d = d.loc[d.included.astype(str).str.lower().isin(['true', '1']) &
              d.compartment.isin(['Surface', 'Deep', 'RootAdjacent'])].copy()
    d['site'] = d.site.astype(int)
    km = d.groupby('site').transect_km.mean().sort_values()
    mat = np.vstack([abundance[d.loc[d.site.eq(site), 'sample_index']].mean(0) for site in km.index])
    exclude = set((INPUT / 'excluded_genomes.txt').read_text().split())
    mat[:, trait.index.isin(exclude)] = 0
    original = model['P'].reindex(trait.index)
    eligible_orig = original.km_all_nsite.to_numpy() >= 10
    keep = ~trait.index.isin(exclude)
    np.testing.assert_array_equal((mat > 0).sum(axis=0)[keep], original.km_all_nsite.to_numpy()[keep])
    h = pd.read_table(STUDY.parent / 'revision/habitat_tests_by_family.tsv.gz', index_col='family',
                      usecols=['family', 't_km', 'habitat_marker_km', 'site_both_km'])
    ref = pd.read_table(STUDY / 'results/sensitivity/revision_block10_by_marker.tsv.gz')
    ref = ref.loc[ref.variable.eq('km')].set_index('family').join(h).reindex(names)
    stable = np.flatnonzero(ref.stable.eq(1).to_numpy())
    assert len(stable) == 119
    return model, x, trees, km, mat, eligible_orig, ref, stable


def fit(pref, eligible):
    model, x, trees, _, _, _, _, _ = WORK
    trait = model['T']
    keep = np.isfinite(pref) & eligible & trait.completeness.notna().to_numpy()
    iy = np.flatnonzero(keep)
    y = pref[iy]
    covariates = trait[list(COV)].to_numpy()
    groups = pd.factorize(trait.stratum.iloc[iy])[0]
    t, df, gs, ng = model['test'](y, groups, covariates[iy], x[iy])
    row, col = gs.nonzero()
    vary = np.bincount(col[gs.data < ng[row]], minlength=x.shape[1]) >= 3
    j = np.flatnonzero(vary)
    q = false_discovery_control(2 * tdist.sf(np.abs(t[j]), df))
    selection = set(trait.index[iy])
    best = None
    for lam in [1.0, .95, .9, .8, .7, .5, .3]:
        contrasts = [model['contrasts'](model['transform'](tree, lam), selection, lam) for tree in trees]
        M, dist, tips = zip(*contrasts)
        idx = np.concatenate([trait.index.get_indexer(l) for l in tips])
        z = sp.block_diag([sp.csr_matrix(m) for m in M], format='csr')
        yc = z @ pref[idx].astype(np.float32)
        cc = z @ covariates[idx].astype(np.float32)
        yr = yc - cc @ np.linalg.lstsq(cc, yc, rcond=None)[0]
        ll = -.5 * len(yr) * np.log(yr @ yr / len(yr)) - .5 * np.log(np.concatenate(dist)).sum()
        if best is None or ll > best[0]:
            best = (ll, lam, z, idx, yr, cc)
    _, lam, z, idx, yr, cc = best
    Q, _ = np.linalg.qr(cc)
    xa = x[idx][:, j]
    n = np.asarray(xa.sum(0)).ravel()
    xc = (z @ xa).astype(float)
    projected = xc.T @ Q
    ss = np.asarray(xc.power(2).sum(0)).ravel() - (projected**2).sum(1)
    tvar = xc.T @ yr - projected @ (Q.T @ yr)
    r = np.clip(tvar / np.sqrt(np.maximum(ss, 1e-12) * (yr @ yr)), -.999999, .999999)
    testable = (n >= 5) & (len(idx) - n >= 5) & (ss >= 1e-8)
    df = len(yr) - 4
    tt = r * np.sqrt(df / (1 - r**2))
    qt = np.ones(len(j))
    qt[testable] = false_discovery_control(2 * tdist.sf(np.abs(tt[testable]), df))
    both = j[(q < .05) & (qt < .05) & (t[j] * tt > 0)]
    return both, t, len(iy), lam


def run(seed):
    _, _, _, km, mat, eligible_orig, ref, stable = WORK
    size = 10
    rng = np.random.default_rng(700000 + 1000 * size + seed)
    blocks = [np.arange(i, min(i + size, len(km))) for i in range(0, len(km), size)]
    drawn = np.concatenate([blocks[ix] for ix in rng.integers(0, len(blocks), len(blocks))])
    m = mat[drawn]
    with np.errstate(divide='ignore', invalid='ignore'):
        pref = (m * km.to_numpy()[drawn, None]).sum(0) / m.sum(0)
    pref = np.array([float(f'{v:.6g}') for v in pref])
    g = {'repeat': (m > 0).sum(0) >= 10, 'fixed': eligible_orig,
         'unique': (mat[np.unique(drawn)] > 0).sum(0) >= 10}
    rows = []
    counts = []
    for gate in VARS:
        if gate not in GATES:
            continue
        both, t, n, lam = fit(pref, g[gate])
        passed = np.isin(stable, both) & (t[stable] * ref.t_km.to_numpy()[stable] > 0)
        counts.append([seed, gate, len(both), n, lam, passed.sum()])
        rows.extend(zip([seed] * len(stable), [gate] * len(stable), ref.index[stable], passed))
    return rows, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replicates', type=int, default=100)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--gates', nargs='+', choices=VARS, default=['repeat','fixed','unique'])
    args = parser.parse_args()
    global WORK, GATES
    WORK = load_model()
    GATES = set(args.gates)
    rows, counts = [], []
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context('fork')) as pool:
        for rs, cs in pool.map(run, range(1, args.replicates + 1)):
            rows.extend(rs)
            counts.extend(cs)
            print(cs, flush=True)
    counts = pd.DataFrame(counts, columns=['seed', 'gate', 'two_test_hits', 'species', 'lambda', 'stable_hits'])
    counts.to_csv(HERE / 'transect_resampling_draw_counts.tsv', sep='\t', index=False)
    s = pd.DataFrame(rows, columns=['seed', 'gate', 'family', 'hits'])
    s.to_csv(HERE / 'transect_resampling_by_draw.tsv.gz', sep='\t', index=False)
    ref = WORK[-2]
    observed = s.groupby(['family', 'gate']).hits.mean().unstack().join(ref.support_block10)
    observed.to_csv(HERE / 'transect_resampling_compare.tsv', sep='\t')
    print('Support >= 90%', (observed >= .90).sum().to_dict(), flush=True)
    examples = pd.read_table(STUDY / 'results/loci_figure_families.tsv').set_index('focal_family')
    print(examples[['label']].join(observed).to_string(), flush=True)
    if args.replicates == 100 and 'repeat' in GATES:
        print('Largest published fit difference in support',
              abs(observed.repeat - observed.support_block10).max(), flush=True)
        archived = pd.read_table(STUDY / 'results/sensitivity/revision_block10_per_run.tsv')
        repeat = counts.loc[counts.gate.eq('repeat'), 'two_test_hits'].to_numpy()
        difference = repeat - archived.two_test_km.to_numpy()
        print('Repeats arm and archived two-test calls: maximum absolute difference',
              abs(difference).max(), flush=True)


if __name__ == '__main__':
    main()
