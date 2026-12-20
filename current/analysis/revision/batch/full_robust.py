"""Run full-denominator matched-batch Huber tests using the sparse RLM backend."""
import argparse
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse

from refit import HERE, OUT, PAIRS, PREPARED, as_tsv, read
from robust import Tree, bh, fit_extension, load_inputs, pooled_pics

SPARSE_TEST = HERE.parent / 'null'
sys.path.insert(0, str(SPARSE_TEST))
from analysis import fit_sparse


def phenotype_fit(key, g, p, x, f, mi, phylos, se, rng, nperm):
    v = p[f'{key}_all']
    ok = np.isfinite(v) & p[f'{key}_all_n'].ge(10)
    ok = ok & g.completeness.notna().reindex(ok.index, fill_value=False)
    ok = ok & se.gt(0).reindex(ok.index, fill_value=False) & np.isfinite(se.reindex(ok.index))
    included = set(p.index[ok])
    trees = [Tree(ph, included) for ph in phylos
             if len(included & {t.name for t in ph.get_terminals()}) >= 3]
    indices = [[mi[tip] for tip in t.tipnames] for t in trees]
    ys = [v.loc[t.tipnames].to_numpy(float) for t in trees]
    std = [se.loc[t.tipnames].to_numpy(float) for t in trees]
    exts, scale, mix, _ = fit_extension(trees, ys, std)
    matrices, observed, perm = pooled_pics(trees, exts, ys, nperm, rng)
    subsets = [x[idx].tocsc() for idx in indices]
    n = sum(map(len, indices))
    carriers = sum(np.asarray(m.sum(0)).ravel() for m in subsets)
    passing = np.flatnonzero((carriers >= 5) & (n - carriers >= 5))
    G = sparse.vstack([b @ m[:, passing] for b, m in zip(matrices, subsets)], format='csc')
    G.eliminate_zeros()
    eligible = np.diff(G.indptr) > 0
    return np.column_stack([observed, perm]), G[:, eligible], np.asarray(f)[passing][eligible], n, scale, mix


def test_one(key, Y, G, ids, n, scale, mix, screen, tree, args):
    ref = read(OUT / f'robust_{key}.tsv').set_index('family')
    check_mask = pd.Index(ids).get_indexer(ref.index)
    assert (check_mask >= 0).all()
    assert len(ids) == ref.n_eligible.iloc[0] and n == ref.n_tips.iloc[0]
    if args.benchmark:
        rng = np.random.default_rng(42)
        draw = rng.choice(len(ids), args.benchmark, replace=False)
        sel = np.union1d(check_mask, draw)
        lookup = np.searchsorted(sel, check_mask)
        G = G[:, sel]
    else:
        lookup = check_mask
    t0 = time.monotonic()
    t, p, draws = fit_sparse(Y, G)
    elapsed = time.monotonic() - t0
    np.testing.assert_allclose(t[lookup], ref.t, atol=1e-10, rtol=1e-10)
    np.testing.assert_allclose(p[lookup], ref.p, atol=1e-10, rtol=1e-10)
    np.testing.assert_array_equal(draws[lookup], ref.nnull)
    print(f'{key}: {len(p)} fits, {G.nnz} nonzero contrasts in {elapsed:.1f} seconds, '
          f'{len(ref)} robust fits match frozen NumPy to 1e-10 with identical stopping', flush=True)
    if args.benchmark:
        return None
    valid = np.isfinite(p)
    q = np.full(p.shape, np.nan)
    q[valid] = bh(p[valid], valid.sum())
    z = pd.DataFrame(dict(family=ids, contrast=key, t=t, p=p, q=q, nnull=draws)).set_index('family')
    z['screen_t'] = screen[f't_{key}'].reindex(z.index)
    z['tree_t'] = tree[f't_{key}'].reindex(z.index)
    z['screen_q'] = screen[f'q_{key}'].reindex(z.index)
    z['tree_q'] = tree[f'q_{key}'].reindex(z.index)
    z['two_tests'] = (z.screen_q.lt(.05) & z.tree_q.lt(.05) &
                      (np.sign(z.screen_t) == np.sign(z.tree_t)))
    z['three_tests'] = z.two_tests & z.q.lt(.05) & (np.sign(z.t) == np.sign(z.screen_t))
    z.reset_index().to_csv(OUT / f'robust_full_{key}.tsv.gz', sep='\t', index=False, float_format='%.16g')
    certified = ref.index[ref.three_tests_lower_bound]
    assert z.loc[certified, 'three_tests'].all()
    return dict(contrast=key, tips=n, eligible=len(ids), finite=int(valid.sum()),
                robust_hits=int(z.q.lt(.05).sum()), concordant_three=int(z.three_tests.sum()),
                elapsed=elapsed, scale=scale, mix=mix)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--benchmark', type=int, default=0,
                        help='Run this many random families plus candidate references for one axis.')
    args = parser.parse_args()
    g, p, x, f, mi, phylos = load_inputs(PREPARED)
    se = read(PREPARED / 'se.tsv').set_index('mag')
    screen = read(OUT / 'screen.tsv.gz').set_index('og')
    tree = read(OUT / 'tree.tsv.gz', index_col=0)
    rng = np.random.default_rng(17)
    info = []
    for key, _, _ in PAIRS:
        Y, G, ids, n, scale, mix = phenotype_fit(key, g, p, x, f, mi, phylos, se[f'se_{key}'], rng, 1000)
        print(f'{key}: prepared {len(ids)} eligible families, {n} tree tips, '
              f'{G.nnz / len(ids):.1f} nonzero contrasts per eligible family', flush=True)
        result = test_one(key, Y, G, ids, n, scale, mix, screen, tree, args)
        if args.benchmark:
            return
        info.append(result)
    summary = pd.DataFrame(info)
    as_tsv(summary, 'robust_full_counts.tsv')
    print(summary.to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
