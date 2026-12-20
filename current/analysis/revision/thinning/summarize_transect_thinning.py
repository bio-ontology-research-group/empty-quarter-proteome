#!/usr/bin/env python3
"""Verify transect-control outputs and summarize family-level retention."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--review', type=Path, default=HERE.parents[1])
    p.add_argument('--results', type=Path, default=HERE / 'transect_thinning')
    args = p.parse_args()
    r = args.results
    counts = pd.read_table(r / 'counts.tsv').set_index(['mode','seed'])
    libs = pd.read_table(r / 'sampled_libraries.tsv.gz')
    old = pd.read_table(r / 'original_families.tsv.gz')
    new = pd.read_table(r / 'new_calls.tsv.gz')
    ref = pd.read_table(args.review / 'revision/transect/results/original_families_comparison.tsv').set_index('family')
    examples = pd.read_table(args.review / 'sorting_draft/results/loci_figure_families.tsv').set_index('focal_family')
    batch = libs.loc[libs['mode'].eq('largest_batch')]
    batch_n = batch.groupby('site').size()
    audit = pd.read_table(args.review / 'revision/transect/results/library_audit.tsv').set_index('sample_id')
    sampled = libs.loc[libs.seed.gt(0)]
    assert not sampled.duplicated(['mode', 'seed', 'sample_id']).any()
    assert audit.loc[sampled.sample_id].batch_status.eq('complete').all()
    assert sampled.groupby(['mode','seed']).size().eq(97).all()
    assert sampled.groupby(['mode','seed']).site.nunique().eq(37).all()
    for _, g in sampled.loc[sampled['mode'].eq('same_sites_and_counts')].groupby('seed'):
        pd.testing.assert_series_equal(g.groupby('site').size(), batch_n)
    assert (new.screen_t * new.tree_t).gt(0).all() and (new[['screen_q','tree_q']] < .05).all().all()
    n = new.groupby(['mode','seed']).size().reindex(counts.index, fill_value=0)
    np.testing.assert_array_equal(n, counts.two_test_hits)
    assert old.groupby(['mode','seed']).size().eq(381).all()
    for key, include in [('original', ref.index), ('stable', ref.index[ref.stable.eq(True)]),
                         ('joint', ref.index[ref.robust.eq(True)])]:
        x = old.loc[old.family.isin(include)].groupby(['mode','seed']).retained.sum().reindex(counts.index)
        np.testing.assert_array_equal(x, counts[f'{key}_retained'])
    sign = np.sign(ref.original_screen_t)
    t_expected = old.family.map(sign)
    support = (old.screen_t * t_expected > 0) & (old.tree_t * t_expected > 0)
    support &= (old[['screen_q', 'tree_q']] < .05).all(axis=1)
    np.testing.assert_array_equal(support, old.retained)
    calls = old.loc[old.seed.gt(0)].groupby(['family','mode']).retained.mean().unstack()
    calls.to_csv(r / 'original_family_retention_fraction.tsv', sep='\t')
    print(examples[['label']].join(calls).to_string())
    print('Worked examples under direct fits')
    print(old.loc[old.seed.eq(0) & old.family.isin(examples.index)]
          .set_index(['family','mode']).sort_index()[['screen_q','tree_q','retained']].to_string())
    metrics = ['eligible_species','two_test_hits','original_retained','stable_retained','joint_retained']
    batch_vals = counts.loc[('largest_batch',0), metrics]
    output = []
    for mode, g in counts.loc[counts.index.get_level_values('seed') > 0].groupby(level='mode'):
        for metric in metrics:
            x = g[metric]
            output.append(dict(mode=mode, metric=metric, draws=len(x), median=x.median(),
                               p025=x.quantile(.025), p975=x.quantile(.975), minimum=x.min(), maximum=x.max(),
                               largest_batch=batch_vals[metric], draws_at_or_below_batch=(x <= batch_vals[metric]).sum()))
    s = pd.DataFrame(output)
    s.to_csv(r / 'resampling_summary.tsv', sep='\t', index=False)
    print(s.to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
