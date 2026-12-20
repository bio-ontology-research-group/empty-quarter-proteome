#!/usr/bin/env python3
"""Continuous habitat association by phylogenetically matched, edge-disjoint tip pairs."""
import argparse
import os
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
from scipy.stats import t as tdist

from calibration import stage_inputs
from precision import HERE, VARS
import robust_permutration as rpm


COV = ['completeness', 'contamination', 'size']


def simulate(P, X, trees, nplant, h2, replicate):
    """Same seed formula, order, effects, and candidate pool as the archived generator."""
    rng = np.random.default_rng(9000 + replicate + int(h2 * 1000))
    observed = P.copy()
    truth = {}
    for key in VARS:
        bm = {}

        def visit(clade, parent):
            value = parent + rng.normal(0, np.sqrt(max(clade.branch_length or 0, 0)))
            if clade.is_terminal():
                bm[clade.name] = value
            for child in clade.clades:
                visit(child, value)

        for tree in trees:
            for clade in tree.root.clades:
                visit(clade, 0.0)
        z = P.index.to_series().map(bm).to_numpy(float).copy()
        missing = ~np.isfinite(z)
        z[missing] = rng.normal(np.nanmean(z), np.nanstd(z), missing.sum())
        z = (z - z.mean()) / z.std()
        z = np.sqrt(h2) * z + np.sqrt(1 - h2) * rng.normal(0, 1, len(z))
        col = rpm.VARS[key][0]
        real = P[col].to_numpy(float)
        ok = np.isfinite(real)
        carriers = np.asarray(X[ok].sum(0)).ravel()
        pool = np.flatnonzero((carriers >= 20) & (carriers <= 1000))
        chosen = rng.choice(pool, nplant, replace=False)
        effects = np.where(np.arange(nplant) < nplant // 2, 0.25, 0.5) * rng.choice([-1, 1], nplant)
        z += np.asarray(X[:, chosen] @ effects).ravel()
        z = (z - z[ok].mean()) / z[ok].std()
        observed[col] = np.where(ok, np.nanmean(real) + np.nanstd(real) * z, np.nan)
        truth[key] = (chosen, effects)
    return observed, truth


def edge_disjoint_pairs(phylos, selection):
    pairs = []

    def visit(clade):
        if clade.is_terminal():
            return clade.name if clade.name in selection else None
        remaining = sorted(name for child in clade.clades if (name := visit(child)) is not None)
        pairs.extend(zip(remaining[::2], remaining[1::2]))
        return remaining[-1] if len(remaining) % 2 else None

    for tree in phylos:
        visit(tree.root)
    assert len(set(m for p in pairs for m in p)) == 2 * len(pairs)
    return np.asarray(pairs).T


class PairModel:
    def __init__(self, T, P, X, mi, trees, key):
        self.col, ncol = rpm.VARS[key]
        ok = np.isfinite(P[self.col]) & (P[ncol] >= 10) & np.isfinite(T.loc[P.index,COV]).all(axis=1)
        self.a, self.b = edge_disjoint_pairs(trees, set(P.index[ok]))
        assert ok.index.equals(P.index) and ok.loc[np.concatenate([self.a,self.b])].all()
        xa = X[[mi[m] for m in self.a]]
        xb = X[[mi[m] for m in self.b]]
        dx = (xa - xb).tocsc(); dx.eliminate_zeros()
        c = T.loc[self.a, COV].to_numpy() - T.loc[self.b, COV].to_numpy()
        # Orient each pair by its sorted identifiers. Include an intercept for that orientation.
        z = np.column_stack([np.ones(len(c)), c])
        self.q, _ = np.linalg.qr(z)
        self.df = len(c) - z.shape[1] - 1
        valid = np.flatnonzero(np.asarray(dx.getnnz(axis=0)).ravel() >= 5)
        dx = dx[:, valid]
        norm = np.asarray(dx.power(2).sum(0)).ravel() - ((dx.T @ self.q) ** 2).sum(1)
        self.valid = valid[norm > 1e-8]
        self.norm = norm[norm > 1e-8]
        self.x = dx[:, norm > 1e-8]

    def fit(self, p):
        y = p.loc[self.a, self.col].to_numpy() - p.loc[self.b, self.col].to_numpy()
        assert np.isfinite(y).all()
        r = y - self.q @ (self.q.T @ y)
        corr = (self.x.T @ r) / np.sqrt(self.norm * (r @ r))
        corr = np.clip(corr, -0.999999, 0.999999)
        test = corr * np.sqrt(self.df / (1 - corr ** 2))
        q = rpm.bh(2 * tdist.sf(np.abs(test), self.df))
        return self.valid[q < .05], np.sign(test[q < .05])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--replicates', type=int, default=10)
    args = ap.parse_args()
    with tempfile.TemporaryDirectory(prefix='proteome-pair-', dir=os.environ['TMPDIR']) as d:
        work = Path(d) / 'cohort'; stage_inputs(work)
        T, P, X, names, mi, trees = rpm.load_inputs(work)
        x_sim = X[[mi[m] for m in P.index]]
        T['size'] = np.log10(T.size_bp / (T.completeness / 100))
        models = {k: PairModel(T, P, X, mi, trees, k) for k in VARS}
        rows = []
        actual = []
        for k, model in models.items():
            called, _ = model.fit(P)
            actual.extend((k, names[i]) for i in called)
        for n in (0, 30, 100, 300):
            for h in (0, .5, 1):
                for r in range(1, args.replicates + 1):
                    p, truth = simulate(P, x_sim, trees, n, h, r)
                    for k, model in models.items():
                        called, signs = model.fit(p)
                        ii, eff = truth[k]
                        e = dict(zip(ii, np.sign(eff)))
                        rows.append(dict(nplant=n, h2=h, replicate=r, contrast=k, pairs=len(model.a),
                                         tested=len(model.valid), planted_tested=int(np.isin(ii, model.valid).sum()),
                                         calls=len(called), true=int(np.isin(called, ii).sum()),
                                         wrong_sign=sum(int(s != e[i]) for i, s in zip(called, signs) if i in e)))
    output = pd.DataFrame(rows)
    output.to_csv(HERE / 'pair_baseline.tsv', sep='\t', index=False)
    pd.DataFrame(actual, columns=['contrast', 'family']).to_csv(HERE / 'pair_baseline_observed.tsv', sep='\t', index=False)
    counts = output.groupby(['nplant', 'h2', 'replicate'])[['calls', 'true', 'planted_tested']].sum()
    counts['precision'] = counts.true / counts.calls.replace(0, np.nan)
    counts['power_testable'] = counts.true / counts.planted_tested.replace(0, np.nan)
    counts.groupby(['nplant', 'h2']).median().to_csv(HERE / 'pair_baseline_summary.tsv', sep='\t')


if __name__ == '__main__':
    main()
