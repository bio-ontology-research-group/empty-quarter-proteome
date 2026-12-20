#!/usr/bin/env python3
"""Compare annotation baselines on the masked family-and-lineage splits."""
import argparse
import gc
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parents[1]
if not (REVIEW / 'sorting_draft/inputs').is_dir():
    REVIEW = REVIEW / 'review-proteome-neon-20261216'
PREDICTORS = ('vote', 'single_neighbour', 'pfam', 'training_prevalence')
PRIOR_STRENGTH = 4
ASSIGNMENT_SEED = 23


def training_domain_model(pfam, labels, train_ids, test_ids, categories):
    """Use smoothed category counts for Pfam sets, backing off to one domain or the prior."""
    train_truth = labels.reindex(train_ids)
    prior = train_truth.value_counts(normalize=True).reindex(categories, fill_value=0)
    mode = prior.idxmax()
    prediction = pd.DataFrame({'pfam': mode, 'pfam_score': prior[mode], 'pfam_source': 'training prevalence'},
                              index=test_ids)
    train_domains = pfam.reindex(train_ids).rename('domain')
    test_domains = pfam.reindex(test_ids).rename('domain')
    train_domains = train_domains[train_domains.map(bool)]
    test_domains = test_domains[test_domains.map(bool)]

    def estimate(tally):
        rows = tally.join(train_truth.rename('category'), how='left')
        counts = rows.groupby(['domain', 'category']).size().unstack(fill_value=0).reindex(columns=categories, fill_value=0)
        support = counts.sum(axis=1)
        probability = (counts + PRIOR_STRENGTH * prior).div(support + PRIOR_STRENGTH, axis=0)
        return pd.DataFrame({'pfam': probability.idxmax(axis=1), 'pfam_score': probability.max(axis=1),
                             'support': support})

    exact = estimate(train_domains.map(','.join).to_frame())
    exact = test_domains.map(','.join).to_frame().join(exact, on='domain').dropna(subset='pfam')
    exact = exact[exact.support.ge(2)]
    prediction.loc[exact.index, ['pfam', 'pfam_score']] = exact[['pfam', 'pfam_score']]
    prediction.loc[exact.index, 'pfam_source'] = 'exact Pfam set'

    singles = estimate(train_domains.explode().to_frame())
    unresolved = test_domains[~test_domains.index.isin(exact.index)]
    single = unresolved.explode().to_frame().join(singles, on='domain').dropna(subset='pfam')
    single = single.sort_values(['pfam_score', 'support', 'domain'], ascending=[False, False, True], kind='stable')
    single = single[~single.index.duplicated(keep='first')]
    prediction.loc[single.index, ['pfam', 'pfam_score']] = single[['pfam', 'pfam_score']]
    prediction.loc[single.index, 'pfam_source'] = 'one Pfam domain'
    prediction['training_prevalence'] = mode
    return prediction


def single_neighbour(edges, training_prior):
    # W is the fraction of target genera where this partner occurs within the eligible distance.
    candidates = edges.assign(tie_prior=edges.cat.map(training_prior).fillna(0))
    chosen = candidates.sort_values(['weight', 'tie_prior', 'partner'], ascending=[False, False, True], kind='stable')
    chosen = chosen.drop_duplicates('og').set_index('og')
    return chosen[['cat', 'weight', 'partner']].rename(columns={
        'cat': 'single_neighbour', 'weight': 'single_score', 'partner': 'single_partner'})


def record_scores(details, split_rows, mode, rule, split, eligible_count, policy, selected, methods):
    for predictor in methods:
        correct = selected[predictor].eq(selected.truth)
        available = selected[predictor].notna()
        settings = {'split': split, 'lineage': mode, 'rule': rule, 'policy': policy, 'predictor': predictor}
        split_rows.append(dict(settings, eligible=eligible_count, called=int(available.sum()), correct=int(correct.sum()),
                               unclassified=int((~available).sum()), precision=float(correct[available].mean()),
                               coverage=float(available.sum() / eligible_count),
                               profile_supported=int(selected.pfam_source.ne('training prevalence').sum()) if predictor == 'pfam' else None))
        scores = pd.DataFrame({'vote_category': selected.vote, 'predicted_category': selected[predictor], 'correct': correct})
        counts = scores.groupby(['vote_category', 'predicted_category'], dropna=False).correct.agg(called='size', correct='sum').reset_index()
        details.extend(dict(settings, **row) for row in counts.to_dict('records'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--review', type=Path, default=REVIEW)
    parser.add_argument('--out', type=Path, default=HERE / 'results')
    args = parser.parse_args()
    review = args.review.resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(review / 'revision/annotations'))
    from calibrate import calls, eligible, group_by_neighbour, test_families
    from reconcile import MISSING_COG, RULES, annotation

    def read(path, **kwargs):
        return pd.read_table(review / path, **kwargs)

    a = read('revision/annotations/reconciled_families.tsv.gz', index_col='og', keep_default_na=False)
    a['single'] = a.cog.str.len().eq(1)
    a['legacy_unassigned'] = ~a.sequence_dark & a.cog.isin(MISSING_COG)
    original = annotation(review / 'sorting_draft/inputs/og_annot.tsv.gz')
    labels = original.cog[~original.cog.isin(MISSING_COG)].str[0]
    whole = eligible(read('sorting_draft/inputs/og_neighbours.tsv.gz'))
    known = test_families(calls(whole, a, labels))
    grouped = group_by_neighbour(known, whole)
    sizes = grouped.value_counts()
    del known, whole
    gc.collect()
    print(f'{len(grouped)} eligible families in {len(sizes)} frozen connected groups', flush=True)
    pfam = original.pfam.reindex(grouped.index).map(lambda value: tuple(sorted({
        name.strip() for name in value.split(',') if name.strip() not in {'', '-'}
    })))
    categories = sorted(labels.reindex(grouped.index).unique())
    lineage_edges = eligible(read('revision/inputs/nb.neighbours.tsv.gz',
                                  usecols=['group', 'og', 'n_genera', 'partner', 'n_genera_adjacent']))
    lineage_edges = lineage_edges[lineage_edges.group.isin(['A', 'B']) & lineage_edges.og.isin(grouped.index)
                                  & lineage_edges.partner.isin(labels.index)].copy()
    lineage_edges['weight'] = lineage_edges.n_genera_adjacent / lineage_edges.n_genera
    lineage_edges['cat'] = lineage_edges.partner.map(labels)
    layers = {part: rows[['og', 'partner', 'weight', 'cat']] for part, rows in lineage_edges.groupby('group')}
    ids = {part: pd.Index(rows.og.unique(), name='og').sort_values() for part, rows in layers.items()}
    del lineage_edges, a, original
    gc.collect()
    rng = np.random.default_rng(ASSIGNMENT_SEED)
    assignments = rng.integers(0, 2, (40, len(sizes)))[20:]
    reference = read('revision/mask/neighbour_calibration_sensitivity.tsv')
    reference = reference[reference.masked_test_labels & reference.choice.eq('fixed')].set_index(['split', 'lineage', 'rule'])
    category_ref = read('revision/mask/independent.tsv')
    category_ref = category_ref[category_ref.masked].set_index(['split', 'group', 'rule', 'category']).sort_index()
    pooled_rows = []
    split_rows = []
    evidence = []
    for split, assignment in enumerate(assignments):
        side = grouped.map(dict(zip(sizes.index, assignment)))
        for train, test in [('A', 'B'), ('B', 'A')]:
            mode = f'{train}->{test}'
            train_ids = ids[train][side.reindex(ids[train]).eq(0)]
            test_ids = ids[test][side.reindex(ids[test]).eq(1)]
            assert train_ids.intersection(test_ids).empty
            training_prior = labels.reindex(train_ids).value_counts(normalize=True)
            row_edges = layers[test][layers[test].og.isin(test_ids)]
            hidden_exposure = row_edges.loc[row_edges.partner.isin(test_ids), 'og'].nunique()
            row_edges = row_edges[~row_edges.partner.isin(test_ids)]
            matrix = row_edges.groupby(['og', 'cat']).weight.sum().unstack(fill_value=0)
            strength = matrix.max(axis=1)
            agreement = strength / matrix.sum(axis=1)
            vote = matrix.idxmax(axis=1).rename('vote')
            selected_neighbour = single_neighbour(row_edges, training_prior)
            test_predictions = training_domain_model(pfam, labels, train_ids, test_ids, categories)
            test_predictions['truth'] = labels.loc[test_ids]
            test_predictions = test_predictions.join(vote).join(selected_neighbour)
            test_predictions['rank_tie'] = pd.util.hash_pandas_object(test_predictions.index).to_numpy()
            for rule, (weight_threshold, agreement_threshold) in RULES.items():
                called = matrix.index[strength.ge(weight_threshold) & agreement.ge(agreement_threshold)]
                targets = test_predictions.loc[called].copy()
                expected = reference.loc[split, mode, rule]
                assert len(train_ids) == expected.train_eligible and len(test_ids) == expected.test_eligible
                assert hidden_exposure == expected.test_has_hidden_neighbour
                assert len(targets) == expected.test_called and targets.vote.eq(targets.truth).sum() == round(expected.test_called * expected.precision)
                called_categories = targets.vote.eq(targets.truth).groupby(targets.vote).agg(calls='size', correct='sum')
                pd.testing.assert_frame_equal(called_categories, category_ref.loc[(split, test, rule), ['calls', 'correct']], check_names=False)
                assert targets[list(PREDICTORS)].notna().all().all()
                record_scores(pooled_rows, split_rows, mode, rule, split, len(test_ids), 'identical_vote_targets', targets, PREDICTORS)
                evidence.append(targets.assign(split=split, lineage=mode, rule=rule).reset_index())

                # Also let each baseline choose its own targets with the same call budget.
                for method, confidence in [('single_neighbour', 'single_score'), ('pfam', 'pfam_score')]:
                    own = (test_predictions[test_predictions[method].notna()]
                           .sort_values([confidence, 'rank_tie'], ascending=[False, True]).head(len(targets)))
                    assert len(own) == len(targets)
                    record_scores(pooled_rows, split_rows, mode, rule, split, len(test_ids), 'own_confidence_rank', own, [method])
        print(f'{split + 1} of {len(assignments)} split pairs matched frozen calls and categories', flush=True)

    scores = pd.DataFrame(split_rows)
    strata = pd.DataFrame(pooled_rows)
    app = read('revision/neighbour_calls_by_family.tsv.gz')
    summaries = []
    by_category = []
    for (policy, rule, predictor), rows in scores.groupby(['policy', 'rule', 'predictor']):
        support = strata[strata.policy.eq(policy) & strata.rule.eq(rule) & strata.predictor.eq(predictor)]
        predicted = support.groupby('predicted_category')[['called', 'correct']].sum()
        by_category.append(predicted.assign(precision=predicted.correct / predicted.called, policy=policy, rule=rule, predictor=predictor).reset_index())
        stratum = support.groupby('vote_category')[['called', 'correct']].sum()
        weights = app.loc[app[rule], 'pcat'].value_counts()
        std_precision = np.nan
        if policy == 'identical_vote_targets':
            assert set(weights.index) <= set(stratum.index)
            std_precision = (weights * (stratum.correct / stratum.called)).sum() / weights.sum()
        summaries.append(dict(policy=policy, rule=rule, predictor=predictor, split_directions=len(rows),
                              eligible_events=rows.eligible.sum(), calls=rows.called.sum(), correct=rows.correct.sum(),
                              mean_coverage=rows.coverage.mean(), mean_split_precision=rows.precision.mean(),
                              pooled_precision=rows.correct.sum() / rows.called.sum(), stratum_weighted_precision=std_precision,
                              pfam_with_trained_domain_events=rows.profile_supported.sum(min_count=1)))
    summaries = pd.DataFrame(summaries)
    pd.concat(evidence, ignore_index=True).to_csv(args.out / 'matched_target_predictions.tsv.gz', sep='\t', index=False,
                                                  compression={'method': 'gzip', 'mtime': 0})
    scores.to_csv(args.out / 'split_scores.tsv', sep='\t', index=False)
    pd.concat(by_category, ignore_index=True).to_csv(args.out / 'predicted_categories.tsv', sep='\t', index=False)
    summaries.to_csv(args.out / 'summary.tsv', sep='\t', index=False)
    print(summaries.to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
