#!/usr/bin/env python3
"""Compare retained simulation tables with a common per-seed precision definition."""
import numpy as np
import pandas as pd

from precision import HERE, SOURCE


def main():
    p = SOURCE / 'results'
    original = pd.read_csv(p / 'rp_benchmark/sim_summary_all.tsv', sep='\t')
    conditional = pd.read_csv(p / 'companion_benchmark/conditional_all.tsv', sep='\t')
    original = original.loc[original.rule.eq('rp_both') & original.nplant.ne(0)].rename(
        columns={'var': 'contrast', 'sim': 'replicate', 'discoveries': 's2_calls', 'true': 's2_true'})
    conditional = conditional.rename(columns={'variable': 'contrast', 'seed': 'replicate', 'lambda': 'lam',
                                              'baseline_calls': 's10_calls', 'baseline_true': 's10_true',
                                              'retained_calls': 'conditional_calls', 'retained_true': 'conditional_true'})
    k = ['nplant', 'lam', 'replicate', 'contrast']
    counts = ['s2_calls', 's2_true', 's10_calls', 's10_true', 'conditional_calls', 'conditional_true']
    both = original[k + counts[:2]].merge(conditional[k + counts[2:] + ['precision_gain']], on=k, validate='one_to_one')
    assert len(both) == len(original) == len(conditional) == 360
    both['same_call_count'] = both.s2_calls == both.s10_calls
    both['same_call_and_truth_count'] = both.same_call_count & (both.s2_true == both.s10_true)
    both.to_csv(HERE / 'retained_contrast_comparison.tsv', sep='\t', index=False)
    replicates = both.groupby(k[:3])[counts].sum().reset_index()
    for tag in ('s2', 's10', 'conditional'):
        replicates[f'{tag}_pooled_precision'] = (replicates[f'{tag}_true'] / replicates[f'{tag}_calls'].replace(0, np.nan))
    replicates['conditional_minus_s10_pooled_precision'] = replicates.conditional_pooled_precision - replicates.s10_pooled_precision
    replicates.to_csv(HERE / 'retained_replicate_comparison.tsv', sep='\t', index=False)
    summary = []
    for key, d in both.groupby(k[:2]):
        n, h = key
        r = replicates.loc[(replicates.nplant == n) & (replicates.lam == h)]
        eligible = d['precision_gain'].notna()
        base_mean = (d.loc[eligible, 's10_true'] / d.loc[eligible, 's10_calls']).groupby(d.replicate).mean()
        conditional_mean = (d.loc[eligible, 'conditional_true'] / d.loc[eligible, 'conditional_calls']).groupby(d.replicate).mean()
        summary.append(dict(nplant=n, lam=h, replicates=len(r), contrasts=len(d),
                            matching_contrast_totals=int(d.same_call_count.sum()),
                            matching_contrast_call_and_truth_totals=int(d.same_call_and_truth_count.sum()),
                            matching_replicate_call_and_truth_totals=int(((r.s2_calls == r.s10_calls) & (r.s2_true == r.s10_true)).sum()),
                            s2_median_calls=r.s2_calls.median(), s10_median_calls=r.s10_calls.median(),
                            s2_median_pooled_precision=r.s2_pooled_precision.median(),
                            s10_median_pooled_precision=r.s10_pooled_precision.median(),
                            conditional_median_calls=r.conditional_calls.median(),
                            conditional_median_pooled_precision=r.conditional_pooled_precision.median(),
                            conditional_median_pooled_precision_gain=r.conditional_minus_s10_pooled_precision.median(),
                            s10_mean_rep_mean_precision=base_mean.mean(), conditional_mean_rep_mean_precision=conditional_mean.mean(),
                            original_gate_gain=d.groupby('replicate').precision_gain.mean().mean()))
    pd.DataFrame(summary).to_csv(HERE / 'retained_setting_comparison.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
