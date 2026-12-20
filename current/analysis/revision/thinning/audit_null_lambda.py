#!/usr/bin/env python3
"""Check every null-resampling lambda choice before deciding whether any result needs refitting."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp
import os
from pathlib import Path
import sys
from types import SimpleNamespace

from Bio import Phylo
import numpy as np
import pandas as pd
from scipy import sparse as sp

HERE = Path(__file__).resolve().parent
LAMBDAS = (1., .95, .9, .8, .7, .5, .3)
CONTRASTS = ('RS','RD','DS','km')


def load(study, null, cohort):
    paths = {'a': SimpleNamespace(d=cohort, stratum='family', cov_both=True),
             'np': np, 'pd': pd, 'sp': sp, 'sys': sys, 'os': os}
    source = (null / 'source/habitat_markers.py').read_text()
    exec(source[source.index('T = pd.read_csv'):source.index('rows, cols, ogs')], paths)
    source = (null / 'source/tree_markers.py').read_text()
    tree_code = source[source.index('def contrasts('):source.index('def bh(')]
    dense = ('    n = len(tips); M = np.zeros((len(C), n), dtype=np.float32)\n'
             '    for i, row in enumerate(C):\n'
             '        M[i, list(row.keys())] = list(row.values())')
    csr = ('    indices = [j for row in C for j in row]\n'
           '    data = np.fromiter((v for row in C for v in row.values()), dtype=np.float32)\n'
           '    ptr = np.cumsum([0] + [len(row) for row in C])\n'
           '    M = sp.csr_matrix((data, indices, ptr), shape=(len(C), len(tips)))\n'
           '    M.sort_indices()')
    assert tree_code.count(dense) == 1
    exec(tree_code.replace(dense, csr), paths)
    trees = [Phylo.read(cohort / name, 'newick') for name in ('bac120.tree','ar53.tree')]
    transformed = {lam: [paths['transform'](t, lam) for t in trees] for lam in LAMBDAS}
    source = (study / 'site_resample.py').read_text()
    pref = compile(source[source.index('z = np.load'):source.index("os.makedirs(f'{W}/in")], 'preferences', 'exec')
    return paths, transformed, pref, study / 'inputs'


def choose(draw):
    paths, trees, pref, inputs = FIT
    T = paths['T']
    if draw == 0:
        frame = paths['P'].reindex(T.index)
    else:
        session = dict(np=np, pd=pd, sp=sp, os=os, IN=str(inputs), DRAW=draw)
        exec(pref, session)
        frame = session['out'].set_index('mag').reindex(T.index)
    rows = []
    for key in CONTRASTS:
        col = f'{key}_all'
        ncol = col + ('_nsite' if key == 'km' else '_n')
        select = set(frame.index[(frame[ncol] >= 10) & frame[col].notna() & T.completeness.notna()])
        likelihood = {}
        for lam in LAMBDAS:
            matrices, distances, names = zip(*(paths['contrasts'](tr, select, lam) for tr in trees[lam]))
            c = np.vstack([M @ T.loc[tips, ['completeness','contamination','size']].to_numpy(np.float32)
                           for M, tips in zip(matrices, names)])
            y = np.concatenate([M @ frame.loc[tips, col].to_numpy(np.float32) for M, tips in zip(matrices, names)])
            resid = y - c @ np.linalg.lstsq(c, y, rcond=None)[0]
            k = len(resid)
            likelihood[lam] = -.5*k*np.log(resid@resid/k) - .5*np.log(np.concatenate(distances)).sum()
        full = max(likelihood, key=likelihood.get)
        short = max(LAMBDAS[:3], key=likelihood.get)
        rows.append(dict(draw=draw, contrast=key, full_grid=full, reconstructed_restricted=short,
                         selected_species=len(select), log_likelihood_full=likelihood[full],
                         log_likelihood_restricted=likelihood[short]))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--review', type=Path, default=HERE.parents[1])
    p.add_argument('--cohort', type=Path, default=HERE.parents[2] / 'proteome-full-null/results/s01/in')
    p.add_argument('--workers', type=int, default=5, choices=range(1,6))
    p.add_argument('--out', type=Path, default=HERE / 'null_lambda')
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    st = args.review / 'revision/null/stability'
    old = pd.concat([pd.read_table(st / f'd{i:03}.tsv') for i in range(101)], ignore_index=True)
    ref = old[['draw','key','lambda']].drop_duplicates().rename(columns={'key':'contrast','lambda':'archived_restricted'})
    assert len(ref) == 404
    sys.setrecursionlimit(100000)
    global FIT
    FIT = load(args.review / 'sorting_draft', args.review / 'revision/null', args.cohort)
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context('fork')) as pool:
        for result in pool.map(choose, range(101)):
            rows.extend(result)
            if len(rows) % 40 == 0:
                print(f'{len(rows) // 4} draws checked', flush=True)
    grid = pd.DataFrame(rows).merge(ref, on=['draw','contrast'], validate='one_to_one')
    weighted = pd.read_table(args.review / 'revision/resampling/draws.tsv', dtype={'supported':str})
    alt = weighted[['draw','variable','definition','lambda']].pivot(index=['draw','variable'],columns='definition',values='lambda')
    alt = alt.rename_axis(index=['draw','contrast']).reset_index().rename(columns={'distinct':'observed_distinct_sites','weighted':'observed_weighted_sites'})
    grid = grid.merge(alt, on=['draw','contrast'], validate='one_to_one')
    grid.to_csv(args.out / 'lambda_by_draw.tsv', sep='\t', index=False)
    np.testing.assert_array_equal(grid.reconstructed_restricted, grid.archived_restricted)
    changed = grid.loc[grid.full_grid.ne(grid.archived_restricted)]
    changed.to_csv(args.out / 'changed_draws.tsv', sep='\t', index=False)
    print(f'{len(changed)} of {len(grid)} draw–contrast choices changed', flush=True)
    print(grid.groupby('contrast')[['full_grid','archived_restricted','observed_distinct_sites','observed_weighted_sites']]
          .agg(lambda s: s.value_counts().sort_index().to_dict()).to_string(), flush=True)
    if len(changed):
        raise SystemExit('Refit the changed cases listed in changed_draws.tsv before recounting supports.')
    association = old.loc[old.draw.gt(0)].groupby(['simulation','key','family']).returned.sum()
    original = pd.read_table(args.review / 'revision/null/site_counts.tsv').set_index(['simulation','key','family']).draws_returned
    pd.testing.assert_series_equal(association.rename('draws_returned'), original.sort_index())
    print(f'{association.ge(90).sum()} of {len(association)} simulated three-test associations remain site-stable', flush=True)


if __name__ == '__main__':
    main()
