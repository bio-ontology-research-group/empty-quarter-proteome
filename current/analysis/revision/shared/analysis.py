#!/usr/bin/env python3
"""Full-denominator robust phylogenetic null test with exact sparse regression."""
import argparse
import ctypes
import os
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import norm

from prepare import initialise

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'source'))
import robust_permutration as rpm


def fit_sparse(Y, G):
    lib = ctypes.CDLL(str(ROOT / 'sparse_rlm.so'))
    fp = np.ctypeslib.ndpointer(dtype=np.float64, ndim=1, flags='C_CONTIGUOUS')
    ip = np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags='C_CONTIGUOUS')
    iv = ctypes.c_int
    lib.run_sparse_rlm.argtypes = [fp, iv, iv, ip, ip, fp, iv, fp, fp, fp, ip]
    lib.run_sparse_rlm.restype = None
    t, mu, sd = [np.empty(G.shape[1], dtype=np.float64) for _ in range(3)]
    draws = np.empty(G.shape[1], dtype=np.int32)
    G.sort_indices()
    lib.run_sparse_rlm(np.ascontiguousarray(Y.T, dtype=np.float64).ravel(), Y.shape[0], Y.shape[1] - 1,
                       G.indptr.astype(np.int32), G.indices.astype(np.int32), G.data.astype(np.float64),
                       G.shape[1], t, mu, sd, draws)
    p = 2 * norm.sf(np.abs(t - mu) / sd)
    return t, p, draws


def prepare_phenotype(T, P, mi, phylos, S, nperm, rng, key):
    col, ncol = rpm.VARS[key]
    se = S[f'se_{key}'].to_dict()
    ok = np.isfinite(P[col]) & (P[ncol] >= 10)
    sel = {m for m in P.index[ok] if m in mi and
           pd.notna(T.completeness.get(m, np.nan)) and np.isfinite(se.get(m, np.nan)) and se[m] > 0}
    trees = [rpm.Tree(ph, sel) for ph in phylos]
    trees = [t for t in trees if len(t.tips) >= 3]
    ys = [P.loc[t.tipnames, col].to_numpy(float) for t in trees]
    sds = [np.array([se[n] for n in t.tipnames]) for t in trees]
    exts, scale, mix, _ = rpm.fit_extension(trees, ys, sds)
    matrices = [t.pic(np.eye(len(t.tips)), e)[0] for t, e in zip(trees, exts)]
    yp = np.concatenate([m @ y for m, y in zip(matrices, ys)])
    nulls = [rpm.permutrate(t, y, e, nperm, rng) for t, y, e in zip(trees, ys, exts)]
    yn = np.vstack([m @ d for m, d in zip(matrices, nulls)])
    indices = [np.array([mi[n] for n in t.tipnames], dtype=np.int32) for t in trees]
    return np.column_stack([yp, yn]), matrices, indices, scale, mix


def phenotype_cache(cohort, P, T, mi, phylos, nperm, key):
    cache = ROOT / 'phenotypes' / f'{key}_{nperm}.npz'
    if not cache.exists():
        raise FileNotFoundError(f'Prepare cached phenotype contrasts first: {cache}')
    with np.load(cache) as data:
        assert data['mag_ids'].tolist() == list(mi)
        assert data['observed_pref'].shape == P[rpm.VARS[key][0]].shape
        assert np.array_equal(data['observed_pref'], P[rpm.VARS[key][0]], equal_nan=True)
        assert len(T) == len(mi)
        n = data['trees'].item()
        return (data['y'], [data[f'matrix{i}'] for i in range(n)], [data[f'index{i}'] for i in range(n)],
                data['scale'].item(), data['mix'].item())


def make_cache(nperm):
    cache = ROOT / 'phenotypes'
    cache.mkdir(exist_ok=True)
    import tempfile
    with tempfile.TemporaryDirectory(prefix='proteome-null-phenotype-', dir=os.environ['TMPDIR']) as d:
        cohort, _ = initialise(Path(d))
        T, P, _, _, mi, trees = rpm.load_inputs(cohort)
        S = pd.read_csv(ROOT.parents[1] / 'sorting_draft/results/rp_validation/species_pref_se.tsv.gz', sep='\t').set_index('mag')
        rng = np.random.default_rng(17)
        for key in rpm.VARS:
            out = cache / f'{key}_{nperm}.npz'
            Y, mats, indices, scale, mix = prepare_phenotype(T, P, mi, trees, S, nperm, rng, key)
            values = dict(y=Y, scale=scale, mix=mix, trees=len(mats), mag_ids=list(mi),
                          observed_pref=P[rpm.VARS[key][0]].to_numpy())
            values.update({f'matrix{i}': m for i, m in enumerate(mats)})
            values.update({f'index{i}': idx for i, idx in enumerate(indices)})
            unfinished = out.with_suffix('.partial.npz')
            np.savez(unfinished, **values)
            unfinished.rename(out)
            print(f'{key}: {len(Y)} contrasts, {nperm} permuted phenotypes, scale {scale:.8g}, mix {mix:.8g}', flush=True)


def gene_contrasts(X, names, matrices, indices, dense):
    subsets = [X[i].tocsc() for i in indices]
    n = sum(map(len, indices))
    carriers = sum(np.asarray(x.sum(0)).ravel() for x in subsets)
    passing = np.flatnonzero((carriers >= 5) & (n - carriers >= 5))
    if dense:
        blocks = []
        for start in range(0, len(passing), 1000):
            j = passing[start:start + 1000]
            block = np.vstack([(x[:, j].T @ a.T).T for x, a in zip(subsets, matrices)])
            blocks.append(sparse.csc_matrix(block))
        G = sparse.hstack(blocks, format='csc')
    else:
        G = sparse.vstack([sparse.csr_matrix(a) @ x[:, passing] for x, a in zip(subsets, matrices)], format='csc')
    G.eliminate_zeros()
    eligible = np.diff(G.indptr) > 0
    return np.asarray(names)[passing][eligible], G[:, eligible]


def reference_check(Y, G, ids, key):
    out = ROOT / 'logs' / f'reference-{key}.tsv'
    t, p, s = fit_sparse(Y, G)
    before = time.monotonic()
    tb, pb, sb = rpm.early_test(Y[:, 0], Y[:, 1:], G.toarray())
    elapse = time.monotonic() - before
    df = pd.DataFrame(dict(og=ids, t=t, reference_t=tb, p=p, reference_p=pb, draws=s, reference_draws=sb))
    df.to_csv(out, sep='\t', index=False)
    assert np.allclose(t, tb, atol=1e-10, rtol=1e-10, equal_nan=True)
    assert np.allclose(p, pb, atol=1e-10, rtol=1e-10, equal_nan=True)
    assert np.array_equal(s, sb)
    print(f'{key}: {len(ids)} reference tests matched; NumPy comparison took {elapse:.1f} seconds', flush=True)


def run(args):
    key = args.contrast
    case = ROOT / 'results' / f's{args.replicate:02d}'
    out = case / f'permutation_{key}.tsv.gz'
    if not args.bench and out.exists() and (case / f'counts_{key}.tsv').exists():
        print(f'{out} already complete')
        return
    T, P, X, names, mi, trees = rpm.load_inputs(case / 'in')
    assert len(T) == len(P) == 5437 and len(names) == 125787
    Y, matrices, indices, scale, mix = phenotype_cache(case, P, T, mi, trees, args.permutations, key)
    before = time.monotonic()
    ids, G = gene_contrasts(X, names, matrices, indices, args.dense_contrasts)
    print(f'{key}: {len(ids)} testable families; mean {G.nnz / len(ids):.1f} nonzero contrasts; '
          f'preparation {time.monotonic() - before:.1f} seconds', flush=True)
    first_two = pd.read_csv(case / 'markers.tsv', sep='\t')
    markers = first_two.loc[first_two['var'].eq(key)]
    all2 = set(markers.loc[markers.bh.eq('all'), 'og'])
    matched2 = set(markers.loc[markers.bh.eq('matched'), 'og'])
    if args.bench:
        rng = np.random.default_rng(48)
        sel = rng.choice(len(ids), args.bench, replace=False)
        sel = np.union1d(sel, np.flatnonzero(np.isin(ids, list(all2 | matched2))))
        ids, G = ids[sel], G[:, sel]
    before = time.monotonic()
    t, p, draws = fit_sparse(Y, G)
    wall = time.monotonic() - before
    print(f'{key}: {len(ids)} permutation regressions in {wall:.1f} seconds; {draws.sum()} total draws, '
          f'{int((draws == args.permutations).sum())} reached the cap', flush=True)
    if args.bench:
        ix = np.union1d(np.arange(min(len(ids), 40)), np.flatnonzero(np.isin(ids, list(all2 | matched2))))
        reference_check(Y, G[:, ix], ids[ix], key)
        return
    q = np.full(p.shape, np.nan)
    valid = np.isfinite(p)
    q[valid] = rpm.bh(p[valid])
    pd.DataFrame(dict(og=ids, t=t, p=p, q=q, draws=draws)).to_csv(out, sep='\t', index=False, float_format='%.17g')
    screen = pd.read_csv(case / 'main.tsv.gz', sep='\t', index_col=0)
    sign_agrees = np.sign(screen.loc[ids, f't_{key}']) == np.sign(t)
    third = set(ids[(q < .05) & sign_agrees])
    row = pd.DataFrame([dict(replicate=args.replicate, contrast=key, genomes=len(T),
                             permutations=args.permutations, species=sum(map(len, indices)),
                             eligible=len(ids), finite=int(valid.sum()), permutation_sig=int((q < .05).sum()),
                             two_test=len(all2), three_test=len(third & all2),
                             two_test_matched=len(matched2), three_test_matched=len(third & matched2),
                             draws_total=int(draws.sum()), draws_at_max=int((draws == args.permutations).sum()),
                             scale=scale, mix=mix, wall_seconds=wall)])
    row.to_csv(case / f'counts_{key}.tsv', sep='\t', index=False)
    print(row.to_string(index=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', action='store_true')
    parser.add_argument('--permutations', type=int, default=1000)
    parser.add_argument('--replicate', type=int)
    parser.add_argument('--contrast', choices=list(rpm.VARS))
    parser.add_argument('--bench', type=int, default=0, help='Small catalogue for numerical validation only.')
    parser.add_argument('--dense-contrasts', action='store_true',
                        help='Compute each block via the frozen code’s dense multiplication.')
    args = parser.parse_args()
    if args.cache:
        make_cache(args.permutations)
    else:
        run(args)


if __name__ == '__main__':
    main()
