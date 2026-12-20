#!/usr/bin/env python3
"""Re-evaluate edge-disjoint pairs with weights appropriate for Brownian tip differences."""
import argparse
import tempfile
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import t as tdist

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parents[1]
sys.path.insert(0, str(REVIEW / 'revision/shared'))
from pair_baseline import COV, PairModel, rpm, simulate
from prepare import initialise


def distances(trees, a, b):
    depths = {}
    parents = {}
    tips = {}
    for tree in trees:
        depths.update(tree.depths())
        for parent in tree.find_clades():
            parents.update({child: parent for child in parent.clades})
            if parent.is_terminal():
                tips[parent.name] = parent
    values = []
    for left, right in zip(a, b):
        x, y = tips[left], tips[right]
        ancestor = {x}
        while x in parents:
            x = parents[x]
            ancestor.add(x)
        z = y
        while z not in ancestor:
            z = parents[z]
        values.append(depths[tips[left]] + depths[y] - 2 * depths[z])
    return np.maximum(values, 0)


class WeightedPairModel:
    def __init__(self, base, T, X, mi, variance):
        keep = variance > 1e-12
        self.a, self.b = base.a[keep], base.b[keep]
        self.col = base.col
        self.scale = 1 / np.sqrt(variance[keep])
        xa = X[[mi[m] for m in self.a]]
        xb = X[[mi[m] for m in self.b]]
        dx = (xa - xb).tocsc()
        dx.eliminate_zeros()
        valid = np.flatnonzero(dx.getnnz(axis=0) >= 5)
        dx = dx[:, valid].multiply(self.scale[:, None]).tocsc()
        c = T.loc[self.a, COV].to_numpy() - T.loc[self.b, COV].to_numpy()
        design = self.scale[:, None] * np.column_stack([np.ones(len(c)), c])
        self.q, _ = np.linalg.qr(design)
        self.df = len(c) - design.shape[1] - 1
        norm = np.asarray(dx.power(2).sum(0)).ravel() - ((dx.T @ self.q) ** 2).sum(1)
        self.valid = valid[norm > 1e-8]
        self.norm = norm[norm > 1e-8]
        self.x = dx[:, norm > 1e-8]

    def fit(self, p):
        y = self.scale * (p.loc[self.a, self.col].to_numpy() - p.loc[self.b, self.col].to_numpy())
        r = y - self.q @ (self.q.T @ y)
        corr = (self.x.T @ r) / np.sqrt(self.norm * (r @ r))
        corr = np.clip(corr, -0.999999, 0.999999)
        test = corr * np.sqrt(self.df / (1 - corr ** 2))
        keep = rpm.bh(2 * tdist.sf(np.abs(test), self.df)) < .05
        return self.valid[keep], np.sign(test[keep])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replicates', type=int, default=10)
    parser.add_argument('--tmpdir', type=Path, default=Path.home() / 'tmp')
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='proteome-pairs-', dir=args.tmpdir) as directory:
        cohort, _ = initialise(Path(directory))
        T, P, X, names, mi, trees = rpm.load_inputs(cohort)
    T['size'] = np.log10(T.size_bp / (T.completeness / 100))
    Xp = X[[mi[m] for m in P.index]]
    models = {}
    for contrast in rpm.VARS:
        base = PairModel(T, P, X, mi, trees, contrast)
        d = distances(trees, base.a, base.b)
        models[contrast] = {'published': base, 'brownian': WeightedPairModel(base, T, X, mi, d),
                            'brownian_plus_tip_noise': WeightedPairModel(base, T, X, mi, d + np.median(d))}
        print(contrast, len(d), (d < 1e-12).sum(), np.quantile(d, [.05, .5, .95]), flush=True)
    results = []
    for nplant in (None, 0, 30, 100, 300):
        for seed in range(1, 31 if nplant==0 else (args.replicates + 1 if nplant is not None else 2)):
            if nplant is not None:
                current, all_truth = simulate(P, Xp, trees, nplant, 1., seed)
            else:
                current, all_truth = P, {}
            for k, types in models.items():
                ids, planted_signs = all_truth.get(k, ([], []))
                truth = dict(zip(ids, np.sign(planted_signs)))
                for name, model in types.items():
                    families, sign = model.fit(current)
                    hit = sum(truth.get(family) == s for family, s in zip(families, sign))
                    results.append(dict(nplant=nplant, replicate=seed, contrast=k, method=name,
                                        calls=len(families), true_signed=hit))
    data = pd.DataFrame(results)
    data.to_csv(HERE / 'pair_baseline_sensitivity.tsv', sep='\t', index=False)
    observed = data.loc[data.nplant.isna()].pivot(index='contrast', columns='method', values='calls')
    grouped = data.groupby(['method', 'nplant', 'replicate'])[['calls', 'true_signed']].sum()
    grouped['precision'] = grouped.true_signed / grouped.calls.replace(0, np.nan)
    print(observed.to_string(), grouped.groupby(['method', 'nplant']).median().to_string(), sep='\n')


if __name__ == '__main__':
    main()
