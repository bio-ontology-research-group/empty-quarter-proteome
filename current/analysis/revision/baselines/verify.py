#!/usr/bin/env python3
"""Recount paired predictions against saved results and check equal call budgets."""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
read = lambda name: pd.read_table(HERE / 'results' / name)
calls = read('matched_target_predictions.tsv.gz')
splits = read('split_scores.tsv')
summary = read('summary.tsv')
keys = ['lineage', 'split', 'rule']
predictors = ['vote', 'single_neighbour', 'pfam', 'training_prevalence']
assert calls[keys + ['og']].duplicated().sum() == 0
assert calls[keys].drop_duplicates().shape[0] == 80
assert calls[predictors].notna().all().all()
all_splits = splits.pivot(index=keys, columns=['policy', 'predictor'], values='called')
assert all_splits.eq(all_splits[('identical_vote_targets', 'vote')], axis=0).all().all()
observed = calls.groupby(keys).size()
assert observed.eq(all_splits[('identical_vote_targets', 'vote')]).all()
for method in predictors:
    matched = splits[splits.policy.eq('identical_vote_targets') & splits.predictor.eq(method)].set_index(keys)
    correct = calls.assign(ok=calls[method].eq(calls.truth)).groupby(keys).ok.sum()
    assert correct.eq(matched.correct).all()
    for rule in ['permissive', 'strict']:
        total = summary[(summary.policy == 'identical_vote_targets') & (summary.predictor == method) & (summary.rule == rule)].iloc[0]
        rows = matched.xs(rule, level='rule')
        assert total.calls == rows.called.sum() and total.correct == rows.correct.sum()
        assert np.isclose(total.mean_split_precision, (rows.correct / rows.called).mean())
print('Verified all paired prediction records and the equal call budgets across all 80 split-direction-rule combinations.')
