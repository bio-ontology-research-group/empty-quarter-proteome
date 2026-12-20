"""Refit all compartment marker tests on recorded same-batch comparisons."""
import argparse
import gzip
import os
from pathlib import Path
import subprocess
import sys
import warnings

import numpy as np
import pandas as pd
from scipy import sparse

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parents[1]
UPSTREAM = REVIEW / 'sorting_draft'
INPUTS = UPSTREAM / 'inputs'
FROZEN = UPSTREAM / 'results'
OUT = HERE / 'results'
PREPARED = OUT / 'input'
PAIRS = [('RS', 'RootAdjacent', 'Surface'), ('RD', 'RootAdjacent', 'Deep'),
         ('DS', 'Deep', 'Surface')]
COV = ('extraction_kit', 'library_kit', 'instrument_id', 'run_number', 'flowcell')


def read(path, **kw):
    return pd.read_csv(path, sep='\t', low_memory=False, **kw)


def as_tsv(frame, name):
    frame.to_csv(OUT / name, sep='\t', index=False, float_format='%.16g')


def write_log_variant(source, arguments, tag):
    """Run the canonical test without the unrelated transect axis or rounding."""
    script = (UPSTREAM / source).read_text()
    start = '    ok = P[col].notna()'
    assert script.count(start) == 1
    script = script.replace(start, "    if key == 'km': continue\n" + start)
    script = script.replace("float_format='%.4g'", "float_format='%.16g'")
    if source == 'tree_markers.py':
        old = '    idx = np.where(tested)[0]'
        assert script.count(old) == 1
        script = script.replace(old, old + '\n    sparse_Ms = [sp.csr_matrix(M) for M in Ms]')
        old = 'np.vstack([M @ x for M, x in zip(Ms, Xt)])'
        assert script.count(old) == 1
        script = script.replace(old, 'np.vstack([M @ x for M, x in zip(sparse_Ms, Xt)])')
    with (OUT / f'{tag}.log').open('w') as log:
        subprocess.run([sys.executable, '-c', script, *map(str, arguments)],
                       check=True, stdout=log, stderr=subprocess.STDOUT)


def load():
    d = read(INPUTS / 'design.tsv').query('included == True').reset_index(drop=True).copy()
    d['site'] = d.site.astype(int)
    manifest = read(INPUTS / 'library_batches.tsv').query("assay == 'shotgun' and not is_control")
    manifest = manifest.loc[manifest.library_id.isin(d.sample_id)].copy()
    ambiguous = set(manifest.loc[manifest.library_id.duplicated(keep=False), 'library_id'])
    fields = ['library_id', *COV]
    definitive = manifest.loc[~manifest.library_id.isin(ambiguous), fields]
    d = d.merge(definitive, left_on='sample_id', right_on='library_id', how='left',
                suffixes=('_design', ''), validate='one_to_one')
    d['batch_status'] = np.select(
        [d.sample_id.isin(ambiguous), d.library_id.isna(), d[list(COV)].isna().any(axis=1)],
        ['multiple run records', 'record not found', 'incomplete batch fields'], default='complete')
    d['batch'] = pd.factorize(pd.MultiIndex.from_frame(d[list(COV)]))[0]
    g = read(INPUTS / 'mag_index.tsv').sort_values('mag_index')
    assert np.array_equal(g.mag_index, np.arange(len(g)))
    m = sparse.load_npz(INPUTS / 'sample_by_mag_coverm_relative_abundance.npz').tocsr()
    a = m[d.sample_index.astype(int).to_numpy()].toarray().astype(float)
    names = g.mag_id.to_numpy()
    excluded = set((INPUTS / 'excluded_genomes.txt').read_text().split())
    return d, a, names, excluded


def average_finite(a, axis=0):
    a = np.asarray(a)
    n = np.isfinite(a).sum(axis=axis)
    y = np.full(n.shape, np.nan, dtype=float)
    np.divide(np.nansum(a, axis=axis), n, out=y, where=n > 0)
    return y


def comparison_sites(d, a, pair, exact, ledger=None):
    """Mean detected log ratios by batch, visit and then site."""
    x = np.log10(a + 1e-6)
    rows = {}
    _, left, right = pair
    for (site, visit), v in d.groupby(['site', 'trip']):
        ds = []
        groups = v.groupby('batch') if exact else [(None, v)]
        for batch, g in groups:
            al = g.index[g.compartment.eq(left)].to_numpy()
            ar = g.index[g.compartment.eq(right)].to_numpy()
            if len(al) and len(ar):
                delta = x[al].mean(0) - x[ar].mean(0)
                usable = (a[al] > 0).any(0) | (a[ar] > 0).any(0)
                ds.append(np.where(usable, delta, np.nan))
                if ledger is not None:
                    ledger.append(dict(contrast=pair[0], exact=exact, site=site, visit=visit,
                        batch=batch, n_left=len(al), n_right=len(ar),
                        left_libraries=','.join(g.loc[al, 'sample_id']),
                        right_libraries=','.join(g.loc[ar, 'sample_id'])))
        if ds:
            rows.setdefault(site, []).append(average_finite(ds))
    sites = np.array(sorted(rows))
    return sites, np.stack([average_finite(rows[s]) for s in sites])


def block_effects(d, y, pair, exact):
    """Site-paired carrier-abundance differences for the old robust examples."""
    _, left, right = pair
    rows = []
    grouping = ['site', 'trip', 'batch'] if exact else ['site', 'trip']
    for keys, g in d.groupby(grouping):
        al = g.index[g.compartment.eq(left)].to_numpy()
        ar = g.index[g.compartment.eq(right)].to_numpy()
        if len(al) and len(ar):
            rows.append((keys[0], keys[1], y[al].mean(0) - y[ar].mean(0)))
    z = pd.DataFrame([r[-1] for r in rows], index=pd.MultiIndex.from_tuples(
        [(r[0], r[1]) for r in rows], names=['site', 'visit']))
    return z.groupby(level=['site', 'visit']).mean().groupby(level='site').mean()


def examples(d, a, names, excluded, old):
    names_index = pd.Index(names)
    x = a.copy()
    x[:, np.isin(names, list(excluded))] = 0
    x /= x.sum(1, keepdims=True)
    paired = old.loc[old.paired & old.variable.isin([r[0] for r in PAIRS])].copy()
    families = paired.family.unique().tolist()
    columns = {}
    with gzip.open(INPUTS / 'og_by_species.tsv.gz', 'rt') as f:
        for line in f:
            family, _, carriers = line.rstrip('\n').split('\t')
            if family in families:
                indices = names_index.get_indexer(carriers.split(','))
                assert (indices >= 0).all()
                columns[family] = 100 * x[:, indices].sum(1)
    y = np.column_stack([columns[f] for f in families])
    tab = []
    for pair in PAIRS:
        for exact in [False, True]:
            comp = d.loc[d.batch_status.eq('complete')] if exact else d
            site_result = block_effects(comp, y, pair, exact)
            rng = np.random.default_rng(20261216)
            bs = rng.integers(len(site_result), size=(10000, len(site_result)))
            effects = site_result.to_numpy()
            lo, hi = np.quantile(effects[bs].mean(1), [.025, .975], axis=0)
            for _, r in paired.loc[paired.variable.eq(pair[0])].iterrows():
                i = families.index(r.family)
                tab.append(dict(family=r.family, contrast=pair[0], exact=exact,
                    sites=len(site_result), points=effects[:, i].mean(), low=lo[i], high=hi[i],
                    original_direction=r.direction, desc=r.desc, release_class=r.class_release))
    effects = pd.DataFrame(tab)
    effects['same_direction'] = effects.points.gt(0) == effects.original_direction.eq('+')
    as_tsv(effects, 'paired_examples_carrier_effects.tsv')


def prepare():
    d, a, names, excluded = load()
    complete = d.loc[d.batch_status.eq('complete')]
    as_tsv(d[['sample_id', 'site', 'trip', 'compartment', 'batch_status', *COV]],
           'library_batch_audit.tsv')
    old = read(REVIEW / 'revision/convergence.tsv')
    examples(d, a, names, excluded, old)
    q = pd.DataFrame({'mag': names})
    std = q.copy()
    all_audit = []
    out = []
    original = read(INPUTS / 'q4_species_pref.tsv').set_index('mag').reindex(names)
    for pair in PAIRS:
        key = pair[0]
        allsites, base = comparison_sites(d, a, pair, False, all_audit)
        sites, measured = comparison_sites(complete, a, pair, True, all_audit)
        b0 = average_finite(base)
        b1 = average_finite(measured)
        n0 = np.isfinite(base).sum(0)
        n1 = np.isfinite(measured).sum(0)
        q[f'{key}_all'] = b1
        q[f'{key}_all_n'] = n1
        rng = np.random.default_rng(4242)
        samples = rng.integers(len(sites), size=(200, len(sites)))
        values = np.stack([average_finite(measured[s]) for s in samples])
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', RuntimeWarning)
            std[f'se_{key}'] = np.nanstd(values, axis=0, ddof=1)
        std[f'ndraw_{key}'] = np.isfinite(values).sum(0)
        shared = (n0 >= 10) & (n1 >= 10) & ~np.isin(names, list(excluded))
        np.testing.assert_array_equal(
            n0[~np.isin(names, list(excluded))],
            original.loc[~np.isin(names, list(excluded)), f'{key}_all_n'])
        # The input retains compactly formatted preferences.
        np.testing.assert_allclose(b0[shared], original[f'{key}_all'][shared], atol=5e-7, rtol=5e-4)
        out.append(dict(contrast=key, original_sites=len(allsites), same_batch_sites=len(sites),
            original_genomes=int((n0[~np.isin(names, list(excluded))] >= 10).sum()),
            matched_genomes=int((n1[~np.isin(names, list(excluded))] >= 10).sum()),
            Pearson=float(np.corrcoef(b0[shared], b1[shared])[0, 1]),
            direction_agreement=float((np.sign(b0[shared]) == np.sign(b1[shared])).mean())))
    q.loc[q.mag.isin(excluded), [f'{k}_all' for k, _, _ in PAIRS]] = np.nan
    q.to_csv(PREPARED / 'q4_species_pref.tsv', sep='\t', index=False, float_format='%.16g')
    std.to_csv(PREPARED / 'se.tsv', sep='\t', index=False, float_format='%.16g')
    ledger = pd.DataFrame(all_audit)
    as_tsv(ledger, 'matched_units.tsv')
    summary = pd.DataFrame(out)
    for exact, name in [(True, 'same_batch'), (False, 'original')]:
        z = ledger.loc[ledger.exact.eq(exact)]
        visits = z.groupby('contrast').apply(lambda g: g[['site', 'visit']].drop_duplicates().shape[0],
                                              include_groups=False)
        libs = z.groupby('contrast').apply(
            lambda g: len(set(','.join(g.left_libraries).split(',')) |
                          set(','.join(g.right_libraries).split(','))), include_groups=False)
        summary[f'{name}_visits'] = summary.contrast.map(visits)
        summary[f'{name}_libraries'] = summary.contrast.map(libs)
    summary['matched_batch_visit_units'] = summary.contrast.map(
        ledger.loc[ledger.exact].groupby('contrast').size())
    as_tsv(summary, 'matched_preferences_summary.tsv')
    print(d.batch_status.value_counts().to_string(), flush=True)
    print(summary.to_string(index=False), flush=True)


def screen():
    for name in ['og_by_species.tsv.gz', 'genome_traits.tsv', 'taxonomy_r232.tsv',
                 'bac120.tree', 'ar53.tree']:
        p = PREPARED / name
        if not p.exists():
            p.symlink_to(INPUTS / name)
    write_log_variant('habitat_markers.py', [PREPARED, OUT / 'screen', '--perm', 0,
        '--splits', 0, '--cov', 'completeness,contamination,size', '--cov-both'], 'screen')
    write_log_variant('tree_markers.py', [PREPARED, INPUTS / 'bac120.tree', INPUTS / 'ar53.tree',
        OUT / 'screen.tsv.gz', OUT / 'tree'], 'tree')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--skip-prepare', action='store_true')
    parser.add_argument('--prepare-only', action='store_true')
    args = parser.parse_args()
    PREPARED.mkdir(parents=True, exist_ok=True)
    if not args.skip_prepare:
        prepare()
    if not args.prepare_only:
        screen()


if __name__ == '__main__':
    main()
