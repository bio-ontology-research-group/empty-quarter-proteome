#!/usr/bin/env python3
"""Pool precision across shared contrasts and apply the historical grouping gate."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
EXPECTED_RULES = {'screen', 'tree', 'permutation', 'screen_tree', 'screen_permutation',
                  'three', 'matched_pairs', 'conditional'}
KEYS = ['nplant', 'share', 'replicate']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--partial', action='store_true')
    args = parser.parse_args()
    grid = pd.read_csv(ROOT / 'grid.tsv', sep='\t', header=None, names=KEYS)
    by_contrast, by_diagnostic = [], []
    for case in grid.itertuples(index=False):
        path = ROOT / 'results' / f'n{case.nplant:03d}_h{case.share:.2f}_s{case.replicate:02d}'
        if args.partial and not (path / 'calls.tsv').exists():
            continue
        d = pd.read_csv(path / 'calls.tsv', sep='\t')
        verify(d)
        assert tuple(d.iloc[0][KEYS]) == tuple(case)
        e = pd.read_csv(path / 'diagnostics.tsv', sep='\t')
        assert len(e) == 4 and len(d) == 32
        assert e.permutation_tested.gt(0).all()
        pair = d.rule.eq('matched_pairs')
        d['planted_testable'] = d.planted_screen_testable
        d.loc[pair, 'planted_testable'] = d.loc[pair, 'contrast'].map(e.set_index('contrast').pair_planted_tested)
        by_contrast.append(d)
        by_diagnostic.append(e)
    if not by_contrast:
        raise SystemExit('No cases complete')
    counts = pd.concat(by_contrast, ignore_index=True)
    diagnostics = pd.concat(by_diagnostic, ignore_index=True)
    totals = counts.groupby(KEYS + ['rule'])[[ 'calls', 'true', 'wrong_sign', 'false',
                                               'false_carrier_overlap', 'planted_testable']].sum().reset_index()
    totals['precision'] = (totals.true - totals.wrong_sign) / totals.calls.replace(0, np.nan)
    totals['recovery'] = (totals.true - totals.wrong_sign) / (4 * totals.nplant.replace(0, np.nan))
    good = totals[totals.nplant > 0].groupby(['nplant', 'share', 'rule'])
    planted = good.agg(replicates=('replicate', 'size'),
                       median_calls=('calls', 'median'), median_true=('true', 'median'),
                       median_precision=('precision', 'median'), median_recovery=('recovery', 'median'),
                       median_wrong_sign=('wrong_sign', 'median'), median_related_false=('false_carrier_overlap', 'median'))
    empty = totals.loc[totals.nplant.eq(0)].groupby(['share', 'rule'])
    habitat_null = empty.agg(replicates=('replicate', 'size'), min_calls=('calls', 'min'),
                             median_calls=('calls', 'median'), max_calls=('calls', 'max'),
                             replicates_with_calls=('calls', lambda x: int(x.gt(0).sum())))
    gate = conditional_gate(counts)

    out = ROOT / 'results'
    counts.to_csv(out / 'counts.tsv', sep='\t', index=False)
    diagnostics.to_csv(out / 'diagnostics.tsv', sep='\t', index=False)
    totals.to_csv(out / 'by_replicate.tsv', sep='\t', index=False)
    planted.to_csv(out / 'planted.tsv', sep='\t')
    habitat_null.to_csv(out / 'habitat_null.tsv', sep='\t')
    gate.to_csv(out / 'conditional_gate.tsv', sep='\t', index=False)
    print(f'{len(by_contrast)} of {len(grid)} complete and verified', flush=True)


def verify(d):
    assert set(d.rule) == EXPECTED_RULES
    assert set(d.contrast) == {'RS', 'RD', 'DS', 'km'}
    assert not d[['contrast', 'rule']].duplicated().any()
    assert d.genomes.eq(5437).all() and d.nperm.eq(1000).all()
    assert (d.true + d.false == d.calls).all()
    assert (d.wrong_sign <= d.true).all()
    assert (d.false_carrier_overlap <= d.false).all()
    assert (d.true <= d.nplant).all()
    pivot = d.pivot(index='contrast', columns='rule', values='calls')
    assert (pivot.three <= pivot.screen_tree).all()
    assert (pivot.three <= pivot.screen_permutation).all()
    assert (pivot.conditional <= pivot.three).all()


def conditional_gate(counts):
    columns = KEYS + ['contrast']
    plant = counts.nplant > 0
    base = counts.loc[plant & counts.rule.eq('three'), columns + ['calls', 'true']]
    kept = counts.loc[plant & counts.rule.eq('conditional'), columns + ['calls', 'true']]
    d = base.merge(kept, on=columns, suffixes=('_base', '_retained'), validate='one_to_one')
    d['base_precision'] = d.true_base / d.calls_base.replace(0, np.nan)
    d['retained_precision'] = d.true_retained / d.calls_retained.replace(0, np.nan)
    d['retained_recall'] = d.true_retained / d.nplant
    d['gain'] = d.retained_precision - d.base_precision
    d.loc[d.calls_base < 2, 'gain'] = np.nan
    rows = []
    for (nplant, share), frame in d.groupby(['nplant', 'share']):
        cohort = frame.loc[frame.gain.notna()].groupby('replicate')
        by_seed = cohort[['base_precision', 'retained_precision', 'retained_recall', 'gain']].mean()
        gain = by_seed.gain.to_numpy()
        if len(gain) >= 2:
            rng = np.random.default_rng(20261205)
            boot = rng.choice(gain, size=(2000, len(gain)), replace=True).mean(1)
            lo, hi = np.quantile(boot, [.025, .975])
        else:
            lo, hi = np.nan, np.nan
        rows.append(dict(nplant=nplant, share=share, evaluable_seeds=len(gain),
                         base_precision=by_seed.base_precision.mean(), retained_precision=by_seed.retained_precision.mean(),
                         retained_recall=by_seed.retained_recall.mean(), mean_gain=by_seed.gain.mean(),
                         low=lo, high=hi, gate_pass=bool(len(gain) >= 10 and by_seed.gain.mean() >= .2 and lo > 0)))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    main()
