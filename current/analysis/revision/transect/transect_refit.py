"""Refit the three geographic marker tests within the largest complete batch."""
import argparse
import ctypes
from pathlib import Path
import subprocess
import sys
import time
import warnings

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import norm

# Importing archived analysis code must not write caches inside its source tree.
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
BATCH_FIELDS = ['extraction_kit', 'library_kit', 'instrument_id', 'run_number', 'flowcell']


def read(path, **kw):
    return pd.read_csv(path, sep='\t', low_memory=False, **kw)


def to_tsv(frame, path):
    frame.to_csv(path, sep='\t', index=False, float_format='%.16g')


def find_review():
    candidates = list(HERE.parents)
    for p in candidates:
        if (p / 'sorting_draft/inputs/design.tsv').is_file():
            return p
    raise FileNotFoundError('Pass --review with the directory containing sorting_draft/inputs.')


def load_design(inputs):
    design = read(inputs / 'design.tsv').query('included == True').reset_index(drop=True)
    design['site'] = design.site.astype(int)
    manifest = read(inputs / 'library_batches.tsv').query("assay == 'shotgun' and not is_control")
    manifest = manifest.loc[manifest.library_id.isin(design.sample_id)]
    ambiguous = set(manifest.loc[manifest.library_id.duplicated(keep=False), 'library_id'])
    complete = manifest.loc[~manifest.library_id.isin(ambiguous), ['library_id', *BATCH_FIELDS]]
    design = design.merge(complete, left_on='sample_id', right_on='library_id', how='left',
                          suffixes=('_design', ''), validate='one_to_one')
    design['batch_status'] = np.select(
        [design.sample_id.isin(ambiguous), design.library_id.isna(),
         design[BATCH_FIELDS].isna().any(axis=1)],
        ['multiple run records', 'record not found', 'incomplete batch fields'], default='complete')
    return design


def prepare(inputs, out, prepared):
    from preference_helpers import transect_preference

    design = load_design(inputs)
    complete = design.loc[design.batch_status.eq('complete')]
    batch = complete.groupby(BATCH_FIELDS, dropna=False).agg(
        n_libraries=('sample_id', 'size'), n_sites=('site', 'nunique'), n_campaigns=('trip', 'nunique'),
        km_min=('transect_km', 'min'), km_max=('transect_km', 'max')).reset_index()
    batch = batch.sort_values(['n_libraries', *BATCH_FIELDS], ascending=[False, *([True] * len(BATCH_FIELDS))])
    selected = complete.loc[complete[BATCH_FIELDS].eq(batch.iloc[0][BATCH_FIELDS]).all(axis=1)]
    assert len(selected) == batch.n_libraries.iloc[0]
    batch['selected'] = np.r_[True, np.zeros(len(batch) - 1, dtype=bool)]
    design['selected'] = design.index.isin(selected.index)
    to_tsv(batch, out / 'batch_coverage.tsv')
    to_tsv(design[['sample_id', 'site', 'trip', 'compartment', 'transect_km', 'batch_status',
                   *BATCH_FIELDS, 'selected']], out / 'library_audit.tsv')
    sites = selected.groupby('site').agg(
        n_libraries=('sample_id', 'size'), n_campaigns=('trip', 'nunique'),
        km=('transect_km', 'mean')).reset_index().sort_values('km')
    to_tsv(sites, out / 'selected_sites.tsv')

    a = sparse.load_npz(inputs / 'sample_by_mag_coverm_relative_abundance.npz').tocsr()
    a = a[design.sample_index.astype(int).to_numpy()].toarray().astype(float)
    names = read(inputs / 'mag_index.tsv').sort_values('mag_index')
    assert np.array_equal(names.mag_index, np.arange(len(names)))
    names = names.mag_id.to_numpy()
    excluded = set((inputs / 'excluded_genomes.txt').read_text().split())
    keep = ~np.isin(names, list(excluded))
    full_value, full_n = transect_preference(a, a > 0, design, sorted(design.site.unique()))
    archived = read(inputs / 'q4_species_pref.tsv').set_index('mag').reindex(names)
    np.testing.assert_array_equal(full_n[keep], archived.km_all_nsite.to_numpy()[keep])
    detected = keep & (full_n > 0)
    np.testing.assert_allclose(full_value[detected], archived.km_all.to_numpy()[detected],
                               atol=.0005, rtol=.0005, equal_nan=True)
    assert np.all(archived.km_all.loc[keep & (full_n == 0)].fillna(0) == 0)
    value, n = transect_preference(a, a > 0, selected, sorted(selected.site.unique()))
    value[~keep] = np.nan

    draw_sites = sites.site.to_numpy()
    m = np.stack([a[selected.index[selected.site.eq(s)]].mean(0) for s in draw_sites])
    km = sites.km.to_numpy()
    rng = np.random.default_rng(4242)
    draws = rng.integers(len(draw_sites), size=(200, len(draw_sites)))
    bootstrap = []
    for ii in draws:
        weight = m[ii]
        total = weight.sum(0)
        estimate = np.full(len(names), np.nan)
        np.divide(weight.T @ km[ii], total, out=estimate, where=total > 0)
        bootstrap.append(estimate)
    boot = np.stack(bootstrap)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        se = np.nanstd(boot, axis=0, ddof=1)
    frame = pd.DataFrame(dict(mag=names, km_all=value, km_all_nsite=n, se_km=se,
                             finite_bootstrap_draws=np.isfinite(boot).sum(0),
                             full_km_all=np.where(keep, full_value, np.nan),
                             full_km_all_nsite=full_n))
    to_tsv(frame, prepared / 'q4_species_pref.tsv')

    cover = []
    for label, obs, preference, detections in [
            ('all_libraries', design, full_value, full_n),
            ('largest_complete_batch', selected, value, n)]:
        cover.append(dict(cohort=label, libraries=len(obs), sites=obs.site.nunique(),
                          visits=len(obs[['site', 'trip']].drop_duplicates()),
                          campaigns=obs.trip.nunique(), km_min=obs.transect_km.min(),
                          km_max=obs.transect_km.max(), km_span=obs.transect_km.max()-obs.transect_km.min(),
                          root_libraries=obs.compartment.eq('RootAdjacent').sum(),
                          deep_libraries=obs.compartment.eq('Deep').sum(),
                          surface_libraries=obs.compartment.eq('Surface').sum(),
                          genomes_at_least_ten_sites=int((np.isfinite(preference) & (detections >= 10) & keep).sum())))
    to_tsv(pd.DataFrame(cover), out / 'cohort_summary.tsv')
    shared = (n >= 10) & (full_n >= 10) & keep
    print(design.batch_status.value_counts().to_string(), flush=True)
    print(batch.head(1).to_string(index=False), flush=True)
    print(pd.DataFrame(cover).to_string(index=False), flush=True)
    print(f'Pearson r = {np.corrcoef(value[shared], full_value[shared])[0, 1]:.6f} '
          f'among {shared.sum()} genomes meeting the site threshold in both cohorts', flush=True)
    return frame


def km_engine(upstream, name, args, log):
    code = (upstream / name).read_text()
    axis_loop = '    ok = P[col].notna()'
    assert code.count(axis_loop) == 1
    code = code.replace(axis_loop, "    if key != 'km': continue\n" + axis_loop)
    code = code.replace("float_format='%.4g'", "float_format='%.16g'")
    if name == 'tree_markers.py':
        old = '    idx = np.where(tested)[0]'
        assert code.count(old) == 1
        code = code.replace(old, old + '\n    sparse_Ms = [sp.csr_matrix(M) for M in Ms]')
        old = 'np.vstack([M @ x for M, x in zip(Ms, Xt)])'
        assert code.count(old) == 1
        code = code.replace(old, 'np.vstack([M @ x for M, x in zip(sparse_Ms, Xt)])')
    with log.open('w') as stream:
        subprocess.run([sys.executable, '-B', '-c', code, *map(str, args)], check=True,
                       stdout=stream, stderr=subprocess.STDOUT)


def run_screen_tree(upstream, inputs, out, prepared):
    for name in ['og_by_species.tsv.gz', 'genome_traits.tsv', 'taxonomy_r232.tsv',
                 'bac120.tree', 'ar53.tree']:
        p = prepared / name
        target = (inputs / name).resolve()
        if p.is_symlink() and p.resolve() != target:
            p.unlink()
        if not p.exists():
            p.symlink_to(target)
        elif p.resolve() != target:
            raise ValueError(f'{p} is not a link to the requested input package.')
    km_engine(upstream, 'habitat_markers.py', [prepared, out / 'screen', '--perm', 0,
        '--splits', 0, '--cov', 'completeness,contamination,size', '--cov-both'], out / 'screen.log')
    km_engine(upstream, 'tree_markers.py', [prepared, inputs / 'bac120.tree',
        inputs / 'ar53.tree', out / 'screen.tsv.gz', out / 'tree'], out / 'tree.log')


def fit_sparse(y, g, library):
    lib = ctypes.CDLL(str(library))
    fp = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags='C_CONTIGUOUS')
    ip = np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags='C_CONTIGUOUS')
    iv = ctypes.c_int
    lib.run_sparse_rlm.argtypes = [fp, iv, iv, ip, ip, fp, iv, fp, fp, fp, ip]
    lib.run_sparse_rlm.restype = None
    t, mu, sd = [np.empty(g.shape[1], dtype=np.float64) for _ in range(3)]
    draws = np.empty(g.shape[1], dtype=np.int32)
    g.sort_indices()
    lib.run_sparse_rlm(np.ascontiguousarray(y.T, dtype=np.float64).ravel(),
        y.shape[0], y.shape[1] - 1, g.indptr.astype(np.int32), g.indices.astype(np.int32),
        g.data.astype(np.float64), g.shape[1], t, mu, sd, draws)
    return t, 2 * norm.sf(np.abs(t - mu) / sd), draws


def robust_test(out, prepared, seed, nperm):
    from robust_permutration import Tree, bh, early_test, fit_extension, load_inputs, permutrate

    library = out / 'sparse_rlm.so'
    source = HERE / 'sparse_rlm.cpp'
    if not library.exists() or library.stat().st_mtime < source.stat().st_mtime:
        subprocess.run(['g++', '-O3', '-std=c++17', '-fopenmp', '-fPIC', '-shared',
                        '-ffp-contract=off', str(source), '-o', str(library)], check=True)
    t0 = time.monotonic()
    traits, prefs, membership, ids, mi, phylos = load_inputs(prepared)
    se = prefs.se_km
    qualifies = (np.isfinite(prefs.km_all) & (prefs.km_all_nsite >= 10)
                 & traits.completeness.notna().reindex(prefs.index, fill_value=False)
                 & np.isfinite(se) & (se > 0))
    keep = set(prefs.index[qualifies])
    trees = [Tree(ph, keep) for ph in phylos
             if len(keep & {tip.name for tip in ph.get_terminals()}) >= 3]
    indices = [[mi[tip] for tip in tr.tipnames] for tr in trees]
    values = [prefs.loc[tr.tipnames, 'km_all'].to_numpy() for tr in trees]
    errors = [se.loc[tr.tipnames].to_numpy() for tr in trees]
    extensions, scale, mix, aic = fit_extension(trees, values, errors)
    pics = [sparse.csr_matrix(tr.pic(np.eye(len(tr.tips)), extension)[0])
            for tr, extension in zip(trees, extensions)]
    rng = np.random.default_rng(seed)
    y0 = np.concatenate([pic @ v for pic, v in zip(pics, values)])
    ysim = np.vstack([pic @ permutrate(tr, v, extension, nperm, rng)
                      for pic, tr, v, extension in zip(pics, trees, values, extensions)])
    y = np.column_stack([y0, ysim])

    subsets = [membership[idx].tocsc() for idx in indices]
    n_species = sum(map(len, indices))
    carriers = sum(np.asarray(m.sum(0)).ravel() for m in subsets)
    passing = np.flatnonzero((carriers >= 5) & (n_species - carriers >= 5))
    g = sparse.vstack([b @ m[:, passing] for b, m in zip(pics, subsets)], format='csc')
    g.sum_duplicates()
    g.eliminate_zeros()
    eligible = np.diff(g.indptr) > 0
    g = g[:, eligible]
    ids = np.asarray(ids)[passing][eligible]
    print(f'Robust test prepared {len(ids)} eligible families, {n_species} genome tips, '
          f'{len(y0)} contrast rows and {nperm} nulls in {time.monotonic() - t0:.1f} seconds', flush=True)

    a = read(out / 'screen.tsv.gz').set_index('og').reindex(ids)
    b = read(out / 'tree.tsv.gz', index_col=0).reindex(ids)
    two = a.q_km.lt(.05) & b.q_km.lt(.05) & (np.sign(a.t_km) == np.sign(b.t_km))
    t_stat, p, draws = fit_sparse(y, g, library)
    rng = np.random.default_rng(42)
    verify = np.union1d(np.flatnonzero(two), rng.choice(len(ids), min(len(ids), 40), replace=False))
    t_ref, p_ref, d_ref = early_test(y0, ysim, g[:, verify].toarray())
    np.testing.assert_allclose(t_stat[verify], t_ref, atol=1e-10, rtol=1e-10)
    np.testing.assert_allclose(p[verify], p_ref, atol=1e-10, rtol=1e-10)
    np.testing.assert_array_equal(draws[verify], d_ref)
    q = np.full(p.shape, np.nan)
    valid = np.isfinite(p)
    q[valid] = bh(p[valid])
    result = pd.DataFrame(dict(family=ids, robust_t=t_stat, robust_p=p, robust_q=q, n_draws=draws,
                               screen_t=a.t_km.to_numpy(), screen_q=a.q_km.to_numpy(),
                               tree_t=b.t_km.to_numpy(), tree_q=b.q_km.to_numpy(), two_tests=two.to_numpy()))
    result['three_tests'] = (result.two_tests & result.robust_q.lt(.05) &
                             (np.sign(result.screen_t) == np.sign(result.robust_t)))
    to_tsv(result, out / 'robust.tsv.gz')
    vals = dict(species=n_species, eligible=len(ids), finite=int(valid.sum()), nulls=nperm, seed=seed,
                shrinkage=False, scale=scale, mix=mix, AIC=aic, reference_checks=len(verify),
                robust_hits=int(result.robust_q.lt(.05).sum()), three_tests=int(result.three_tests.sum()))
    to_tsv(pd.DataFrame([vals]), out / 'robust_info.tsv')
    print(pd.DataFrame([vals]).to_string(index=False), flush=True)


def summarize(review, out):
    screen = read(out / 'screen.tsv.gz').set_index('og')
    tree = read(out / 'tree.tsv.gz', index_col=0)
    robust = read(out / 'robust.tsv.gz').set_index('family')
    scores = screen.rename(columns={'t_km': 'screen_t', 'q_km': 'screen_q'}).join(
        tree.rename(columns={'t_km': 'tree_t', 'q_km': 'tree_q'})).join(
        robust[['robust_t', 'robust_p', 'robust_q', 'n_draws']])
    scores['two_tests'] = (scores.screen_q.lt(.05) & scores.tree_q.lt(.05) &
        (np.sign(scores.screen_t) == np.sign(scores.tree_t)))
    scores['three_tests'] = (scores.two_tests & scores.robust_q.lt(.05) &
        (np.sign(scores.screen_t) == np.sign(scores.robust_t)))
    old = read(review / 'sorting_draft/results/habitat_marker_candidates.tsv.gz')
    old = old.loc[old.variable.eq('km') & old.rp_q.lt(.05) & (np.sign(old.rp_t) == np.sign(old.screen_t))]
    old = old.set_index('family')
    assert old.index.is_unique and len(old) == 381
    g = read(review / 'revision/convergence.tsv').query("variable == 'km'").set_index('family')
    assert g.index.is_unique and g.index.isin(old.index).all()
    assert g.stable.sum() == 119 and g.robust.sum() == 26
    base = old.add_prefix('original_').join(g[['stable', 'robust']].reindex(old.index))
    base[['stable', 'robust']] = base[['stable', 'robust']].eq(True)
    joined = base.join(scores)
    sign_same = np.sign(joined.original_screen_t)
    joined['direction_screen'] = np.sign(joined.screen_t).eq(sign_same)
    joined['direction_tree'] = np.sign(joined.tree_t).eq(sign_same)
    joined['direction_robust'] = np.sign(joined.robust_t).eq(sign_same)
    joined['same_direction_all_three'] = (joined.direction_screen & joined.direction_tree
                                          & joined.direction_robust)
    joined['same_direction_and_two_tests'] = joined.two_tests.eq(True) & joined.direction_screen
    joined['same_direction_and_three_tests'] = joined.three_tests.eq(True) & joined.direction_screen
    to_tsv(joined.reset_index(), out / 'original_families_comparison.tsv')
    rows = []
    for label, cohort in [('original_transect', joined), ('site_stable', joined[joined.stable]),
                          ('jointly_stable', joined[joined.robust])]:
        rows.append(dict(group=label, families=len(cohort), screen_tested=cohort.screen_t.count(),
            tree_tested=cohort.tree_t.count(), robust_tested=cohort.robust_t.count(),
            all_three_tested=cohort[['screen_t', 'tree_t', 'robust_t']].notna().all(axis=1).sum(),
            same_direction_screen=cohort.direction_screen.sum(), same_direction_tree=cohort.direction_tree.sum(),
            same_direction_robust=cohort.direction_robust.sum(),
            same_direction_all_three=cohort.same_direction_all_three.sum(),
            same_direction_and_two_tests=cohort.same_direction_and_two_tests.sum(),
            same_direction_and_three_tests=cohort.same_direction_and_three_tests.sum(),
            reverse_direction_and_three_tests=(cohort.three_tests.eq(True) & ~cohort.direction_screen).sum()))
    summary = pd.DataFrame(rows)
    to_tsv(summary, out / 'retention_summary.tsv')
    universe = dict(families=len(scores), screen_tested=scores.screen_t.count(), tree_tested=scores.tree_t.count(),
        robust_tested=scores.robust_t.count(), screen_hits=scores.screen_q.lt(.05).sum(),
        tree_hits=scores.tree_q.lt(.05).sum(), robust_hits=scores.robust_q.lt(.05).sum(),
        two_tests=scores.two_tests.sum(), three_tests=scores.three_tests.sum(),
        east_three_tests=(scores.three_tests & scores.screen_t.gt(0)).sum(),
        west_three_tests=(scores.three_tests & scores.screen_t.lt(0)).sum())
    to_tsv(pd.DataFrame([universe]), out / 'test_summary.tsv')
    print(pd.DataFrame([universe]).to_string(index=False), flush=True)
    print(summary.to_string(index=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--review', type=Path)
    parser.add_argument('--out', type=Path, default=HERE / 'results')
    parser.add_argument('--seed', type=int, default=17)
    parser.add_argument('--permutations', type=int, default=1000)
    parser.add_argument('--skip-to', choices=['prepare', 'screen', 'robust', 'summary'],
                        default='prepare')
    args = parser.parse_args()
    review = (args.review or find_review()).resolve()
    upstream = review / 'sorting_draft'
    inputs = upstream / 'inputs'
    out = args.out.resolve()
    prepared = out / 'input'
    prepared.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(upstream))
    if args.skip_to == 'prepare':
        prepare(inputs, out, prepared)
    if args.skip_to in ['prepare', 'screen']:
        run_screen_tree(upstream, inputs, out, prepared)
    if args.skip_to != 'summary':
        robust_test(out, prepared, args.seed, args.permutations)
    summarize(review, out)


if __name__ == '__main__':
    main()
