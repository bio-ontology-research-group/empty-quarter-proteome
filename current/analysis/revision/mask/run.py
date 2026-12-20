#!/usr/bin/env python3
"""Check whether annotated held-out families contribute gene-neighbour labels."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parents[1]
sys.path.insert(0, str(REVIEW / 'revision/annotations'))
from calibrate import (calls, eligible, group_by_neighbour, test_families, train_rule,
                       within_rule, TARGET_PRECISION)
from reconcile import MISSING_COG, RULES, annotation, read


def audit(train_edges, test_edges, train_truth, test_truth, known_groups, assignment,
          annotations, labels, mode, split):
    train_ids = train_truth.index[known_groups.reindex(train_truth.index).map(assignment).eq(0)]
    test_ids = test_truth.index[known_groups.reindex(test_truth.index).map(assignment).eq(1)]
    hidden = labels.index.intersection(test_ids)
    restricted = labels.drop(hidden)
    # Fix the target cohort across comparisons, even where masking eliminates all evidence.
    train_edges = train_edges.loc[train_edges.og.isin(train_ids)]
    test_edges = test_edges.loc[test_edges.og.isin(test_ids)]
    hidden_train = train_edges.loc[train_edges.partner.isin(hidden)]
    hidden_test = test_edges.loc[test_edges.partner.isin(hidden)]
    result = []
    for mask, label_pool in [(False, labels), (True, restricted)]:
        training = calls(train_edges, annotations, label_pool)
        testing = calls(test_edges, annotations, label_pool)
        for frame in [training, testing]:
            frame['true'] = labels.reindex(frame.index)
            frame['ok'] = frame.pcat.eq(frame.true)
        for rule, fixed in RULES.items():
            for choice, thresholds in [('fixed', fixed), ('training', train_rule(training, TARGET_PRECISION[rule]))]:
                included = within_rule(testing, *thresholds)
                result.append(dict(split=split, lineage=mode, masked_test_labels=mask,
                                   rule=rule, choice=choice, weight=thresholds[0], agreement=thresholds[1],
                                   train_eligible=len(train_ids), test_eligible=len(test_ids),
                                   test_called=len(included), precision=included.ok.mean(),
                                   train_has_hidden_neighbour=hidden_train.og.nunique(),
                                   test_has_hidden_neighbour=hidden_test.og.nunique()))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--splits', type=int, default=20)
    args = parser.parse_args()
    a = read(REVIEW / 'revision/annotations/reconciled_families.tsv.gz', index_col='og', keep_default_na=False)
    original = annotation(REVIEW / 'sorting_draft/inputs/og_annot.tsv.gz')
    labels = original.cog.str[0].where(~original.cog.isin(MISSING_COG)).dropna()
    a['single'] = a.cog.str.len().eq(1)
    a['legacy_unassigned'] = ~a.sequence_dark & a.cog.isin(MISSING_COG)
    full_edges = eligible(read(REVIEW / 'sorting_draft/inputs/og_neighbours.tsv.gz'))
    full = test_families(calls(full_edges, a, labels))
    groups = group_by_neighbour(full, full_edges)
    sizes = groups.value_counts()
    del full_edges, full
    lineage = eligible(read(REVIEW / 'revision/inputs/nb.neighbours.tsv.gz'))
    layer_edges = {name: lineage.loc[lineage.group.eq(name)] for name in ['A', 'B']}
    del lineage
    known_by_layer = {name: test_families(calls(edges, a, labels)) for name, edges in layer_edges.items()}
    rng = np.random.default_rng(23)
    rng.integers(0, 2, (20, len(sizes)))  # Original family-only hold-outs consumed these draws first.
    rows = []
    for split in range(args.splits):
        assignment = pd.Series(rng.integers(0, 2, len(sizes)), index=sizes.index.to_numpy())
        for train, test in [('A', 'B'), ('B', 'A')]:
            rows.extend(audit(layer_edges[train], layer_edges[test], known_by_layer[train],
                              known_by_layer[test], groups, assignment, a, labels, f'{train}->{test}', split))
        print(f'{split + 1} splits completed', flush=True)
    result = pd.DataFrame(rows)
    baseline = result.loc[~result.masked_test_labels & result.choice.eq('training')].copy()
    baseline['split'] = baseline.split.astype(str) + ':' + baseline.lineage
    old = read(REVIEW / 'revision/annotations/heldout_splits.tsv')
    old = old.loc[old.scheme.eq('lineage_and_family') & old.thresholds.eq('chosen')]
    check = baseline.merge(old, on=['split', 'rule'], validate='one_to_one')
    # Different label masks and exact category ties can slightly change results across pandas releases.
    print('Maximum published count difference', (check.test_called - check.test_n).abs().max(), flush=True)
    print('Maximum published precision difference', (check.precision - check.test_precision).abs().max(), flush=True)
    result.to_csv(HERE / 'neighbour_calibration_sensitivity.tsv', sep='\t', index=False)
    groups = ['masked_test_labels', 'rule', 'choice']
    result['test_coverage'] = result.test_called / result.test_eligible
    result['heldout_cross_vote_share'] = result.test_has_hidden_neighbour / result.test_eligible
    result['train_cross_vote_share'] = result.train_has_hidden_neighbour / result.train_eligible
    print(result.groupby(groups)[['precision', 'test_coverage', 'heldout_cross_vote_share',
                                  'train_cross_vote_share']].mean().to_string())


if __name__ == '__main__':
    main()
