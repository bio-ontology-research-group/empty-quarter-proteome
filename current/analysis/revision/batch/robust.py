"""Reapply the published robust permutation test to two-test candidates.

Families that fail the first two tests cannot enter the three-test set.
Keep those families in the third test's BH denominator with p = 1.
"""
import argparse
import concurrent.futures
import multiprocessing
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse

from refit import OUT, PAIRS, PREPARED, REVIEW, UPSTREAM, as_tsv, read

sys.path.insert(0, str(UPSTREAM))
from robust_permutration import Tree, early_test, fit_extension, load_inputs, permutrate

YP = None
YN = None
G = None


def bh(p, n):
    order = np.argsort(p)
    q = np.empty(len(order))
    q[order] = np.minimum(1, np.minimum.accumulate(
        (p[order] * n / np.arange(1, len(order) + 1))[::-1])[::-1])
    return q


def pooled_pics(trees, extensions, ys, nperm, rng):
    mats = [sparse.csr_matrix(t.pic(np.eye(len(t.tips)), e)[0])
            for t, e in zip(trees, extensions)]
    observed = np.concatenate([m @ y for m, y in zip(mats, ys)])
    null = [permutrate(t, y, e, nperm, rng) for t, y, e in zip(trees, ys, extensions)]
    simulated = np.vstack([m @ r for m, r in zip(mats, null)])
    return mats, observed, simulated


def one_chunk(position):
    a, b = position
    return a, early_test(YP, YN, G[:, a:b])


def run_one(key, genome, pref, matrix, families, mi, phylos, se, screen, phylo, original, args):
    global YP, YN, G
    col, ncol = f'{key}_all', f'{key}_all_n'
    valid = np.isfinite(pref[col]) & pref[ncol].ge(10)
    valid = valid & genome.completeness.notna().reindex(valid.index, fill_value=False)
    valid = valid & se.gt(0).reindex(valid.index, fill_value=False) & np.isfinite(se.reindex(valid.index))
    included = set(pref.index[valid])
    trees = [Tree(ph, included) for ph in phylos
             if len(included & {t.name for t in ph.get_terminals()}) >= 3]
    names = pd.Index([name for tree in trees for name in tree.tipnames])
    cut = np.cumsum([0] + [len(t.tips) for t in trees])
    ys = [pref.loc[names[a:b], col].to_numpy(float) for a, b in zip(cut[:-1], cut[1:])]
    es = [se.loc[names[a:b]].to_numpy(float) for a, b in zip(cut[:-1], cut[1:])]
    ext, scale, mix, aic = fit_extension(trees, ys, es)
    mats, YP, YN = pooled_pics(trees, ext, ys, args.nperm, args.rng)
    fam = pd.Index(families)
    screen = screen.reindex(fam)
    phylo = phylo.reindex(fam)
    ts = screen[f't_{key}'].to_numpy()
    tt = phylo[f't_{key}'].to_numpy()
    two_tests = (screen[f'q_{key}'].lt(.05) & phylo[f'q_{key}'].lt(.05)).to_numpy()
    two_tests = two_tests & (np.sign(ts) == np.sign(tt))
    # Original paired examples are included in the output as an audit, even
    # when they fail the new first two tests. Their extra raw p values enter BH.
    forced = fam.isin(original.loc[original.variable.eq(key) & original.paired, 'family'])
    M = matrix[[mi[n] for n in names]].tocsc()
    counts = np.asarray(M.sum(axis=0)).ravel()
    eligible = (counts >= 5) & (len(names) - counts >= 5)
    # Nonconstant binary profiles have a nonzero independent contrast if
    # at least one tree contains both state values.
    variable = np.zeros(len(families), dtype=bool)
    for a, b in zip(cut[:-1], cut[1:]):
        n = np.asarray(M[a:b].sum(axis=0)).ravel()
        variable |= (n > 0) & (n < b - a)
    eligible &= variable
    checked = np.flatnonzero(eligible & (two_tests | forced))
    assert len(checked)
    G = np.vstack([m @ M[a:b, checked].toarray()
                   for m, a, b in zip(mats, cut[:-1], cut[1:])])
    assert np.all((G**2).sum(0) > 0)
    print(f'{key}: {len(names)} tips, {int(eligible.sum())} eligible families, '
          f'{int(two_tests.sum())} two-test families, {len(checked)} tested including paired examples, '
          f'{args.nperm} nulls', flush=True)
    t = np.full(len(checked), np.nan)
    p = t.copy()
    draws = t.copy()
    indices = [(a, min(a + 32, len(checked))) for a in range(0, len(checked), 32)]
    start = time.monotonic()
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers,
            mp_context=multiprocessing.get_context('fork')) as pool:
        for i, future in enumerate(concurrent.futures.as_completed(
                [pool.submit(one_chunk, x) for x in indices]), start=1):
            a, (t0, p0, n0) = future.result()
            b = a + len(t0)
            t[a:b], p[a:b], draws[a:b] = t0, p0, n0
            if (i % 3 == 0) or (i == len(indices)):
                print(f'{key}: {i} of {len(indices)} batches completed in '
                      f'{time.monotonic() - start:.0f} seconds', flush=True)
    eligible_n = int(eligible.sum())
    q = bh(np.nan_to_num(p, nan=1), eligible_n)
    res = pd.DataFrame(dict(family=fam[checked], contrast=key, t=t, p=p, q_conservative=q,
        nnull=draws, two_tests=two_tests[checked], original_paired_example=forced[checked],
        t_screen=ts[checked], t_tree=tt[checked], n_tips=len(names), n_eligible=eligible_n,
        n_nulls=args.nperm, tip_scale=scale, tip_mix=mix, tip_aic=aic))
    res['three_tests_lower_bound'] = res.two_tests & res.q_conservative.lt(.05) & (
        np.sign(res.t) == np.sign(res.t_screen))
    path_name = f'robust_{key}.tsv'
    as_tsv(res, path_name)
    return res


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nperm', type=int, default=1000)
    parser.add_argument('--workers', type=int, default=3, choices=[1, 2, 3])
    parser.add_argument('--seed', type=int, default=17)
    args = parser.parse_args()
    args.rng = np.random.default_rng(args.seed)
    args.screen = read(OUT / 'screen.tsv.gz').set_index('og')
    args.tree = read(OUT / 'tree.tsv.gz', index_col=0)
    old = read(REVIEW / 'revision/convergence.tsv')
    se = read(PREPARED / 'se.tsv').set_index('mag')
    g, p, x, f, mi, phy = load_inputs(PREPARED)
    out = []
    for key, _, _ in PAIRS:
        out.append(run_one(key, g, p, x, f, mi, phy, se[f'se_{key}'],
                           args.screen, args.tree, old, args))
    all_rows = pd.concat(out, ignore_index=True)
    as_tsv(all_rows, 'robust_three_tests.tsv')
    print(all_rows.groupby('contrast').agg(
        robust_tested=('family', 'size'),
        three_test_lower_bound=('three_tests_lower_bound', 'sum')).to_string(), flush=True)


if __name__ == '__main__':
    main()
