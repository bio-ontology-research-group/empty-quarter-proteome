"""Summarize matched-batch calls against published calls and joint criteria."""
import numpy as np
import pandas as pd

from refit import FROZEN, OUT, PAIRS, REVIEW, as_tsv, read


def rows_for_contrast(key, screen, phylo, original, robust):
    q, t = f'q_{key}', f't_{key}'
    s = screen[[q, t]].rename(columns={q: 'screen_q', t: 'screen_t'})
    m = phylo[[q, t]].rename(columns={q: 'tree_q', t: 'tree_t'})
    z = s.join(m, how='outer')
    z['matched_two_tests'] = (z.screen_q.lt(.05) & z.tree_q.lt(.05) &
                              (np.sign(z.screen_t) == np.sign(z.tree_t)))
    q0 = original.loc[original.variable.eq(key)].set_index('family')
    z['original_two_tests'] = z.index.isin(q0.index)
    rp = q0.rp_q.lt(.05) & (np.sign(q0.rp_t) == np.sign(q0.screen_t))
    z['original_three_tests'] = z.index.isin(q0.index[rp])
    z['retained_original_direction'] = (
        np.sign(z.screen_t) == np.sign(q0.screen_t.reindex(z.index)))
    if robust is not None:
        stats = robust.loc[robust.contrast.eq(key)].set_index('family')
        z = z.join(stats[['q_conservative', 't', 'three_tests_lower_bound']])
    z['contrast'] = key
    return z.rename_axis('family')


def main():
    screen = read(OUT / 'screen.tsv.gz').set_index('og')
    phylo = read(OUT / 'tree.tsv.gz', index_col=0)
    original = read(FROZEN / 'habitat_marker_candidates.tsv.gz')
    old = read(REVIEW / 'revision/convergence.tsv')
    matched_examples = old.loc[old.paired].set_index(['variable', 'family'])
    raw_effects = read(OUT / 'paired_examples_carrier_effects.tsv')
    raw_effects = raw_effects.loc[raw_effects.exact].set_index(['contrast', 'family'])
    perm_path = OUT / 'robust_three_tests.tsv'
    robust = read(perm_path) if perm_path.exists() else None
    briefs = []
    calls = []
    examples = []
    for key, _, _ in PAIRS:
        z = rows_for_contrast(key, screen, phylo, original, robust)
        full_path = OUT / f'robust_full_{key}.tsv.gz'
        if full_path.exists():
            full = read(full_path).set_index('family')
            z = z.join(full[['q', 'three_tests']].rename(
                columns={'q': 'q_full', 'three_tests': 'matched_three_tests'}))
        both = z.matched_two_tests
        first = z.original_two_tests
        stronger = z.original_three_tests
        con = z.retained_original_direction
        target = matched_examples.loc[key]
        previously_robust = z.index.isin(target.index)
        brief = dict(contrast=key, families_eligible=len(z), screen_tested=z.screen_q.notna().sum(),
            tree_tested=z.tree_q.notna().sum(), matched_screen=z.screen_q.lt(.05).sum(),
            matched_tree=z.tree_q.lt(.05).sum(), matched_two_tests=both.sum(),
            original_two_tests=first.sum(), original_two_retained=(both & first & con).sum(),
            original_three_tests=stronger.sum(), original_three_retained_two=(both & stronger & con).sum(),
            original_jointly_robust=previously_robust.sum(),
            original_jointly_robust_retained_two=(both & previously_robust & con).sum())
        if robust is not None:
            three = z.three_tests_lower_bound.eq(True)
            brief['matched_three_tests_lower_bound'] = three.sum()
            brief['original_three_retained_three_lower_bound'] = (three & stronger & con).sum()
            brief['original_jointly_robust_retained_three_lower_bound'] = (three & previously_robust & con).sum()
        if full_path.exists():
            three = z.matched_three_tests.eq(True)
            brief['matched_robust_tested'] = z.q_full.count()
            brief['matched_three_tests'] = three.sum()
            brief['original_three_retained_three'] = (three & stronger & con).sum()
            brief['original_jointly_robust_retained_three'] = (three & previously_robust & con).sum()
        briefs.append(brief)
        calls.append(z.loc[both | first | previously_robust].reset_index())
        a = target[['desc', 'class_release', 'direction', 'screen_q', 'tree_q', 'rp_q']].add_prefix('original_')
        joined = a.join(z).join(raw_effects.loc[key, ['sites', 'points', 'low', 'high']])
        examples.append(joined.reset_index())
    summary = pd.DataFrame(briefs)
    as_tsv(summary, 'matched_marker_counts.tsv')
    all_calls = pd.concat(calls, ignore_index=True)
    all_examples = pd.concat(examples, ignore_index=True)
    as_tsv(all_calls, 'matched_and_original_candidates.tsv')
    as_tsv(all_examples, 'original_jointly_robust_paired_comparison.tsv')
    if 'matched_three_tests' in all_calls and summary.matched_three_tests.notna().all():
        old_three = all_calls.original_three_tests
        new_three = all_calls.matched_three_tests.eq(True)
        retained = all_calls.retained_original_direction
        uniq = [dict(category='matched_two', distinct_families=all_calls.loc[all_calls.matched_two_tests, 'family'].nunique()),
                dict(category='matched_three', distinct_families=all_calls.loc[new_three, 'family'].nunique()),
                dict(category='original_three_compartment', distinct_families=all_calls.loc[old_three, 'family'].nunique()),
                dict(category='original_three_retained_two', distinct_families=all_calls.loc[old_three & all_calls.matched_two_tests & retained, 'family'].nunique()),
                dict(category='original_three_retained_three', distinct_families=all_calls.loc[old_three & new_three & retained, 'family'].nunique()),
                dict(category='original_paired_robust_retained_two', distinct_families=all_examples.loc[all_examples.matched_two_tests & all_examples.retained_original_direction, 'family'].nunique()),
                dict(category='original_paired_robust_retained_three', distinct_families=all_examples.loc[all_examples.matched_three_tests.eq(True) & all_examples.retained_original_direction, 'family'].nunique())]
        as_tsv(pd.DataFrame(uniq), 'matched_distinct_families.tsv')
    print(summary.to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
