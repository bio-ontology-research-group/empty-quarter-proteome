"""Refit Qaidam carrier contrasts using the archived sequence-search hits."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parents[1]
ARCHIVE = REVIEW / 'sorting_draft/results/external_deserts'
HITS = REVIEW / 'revision/inputs/hits.tsv.gz'
MODES = [('original_50pct_80cov', 50, .8), ('remote_30pct_50cov', 30, .5)]


def read(path, **kw):
    return pd.read_csv(path, sep='\t', **kw)


def bh(p, planned=None):
    """BH using finite p values and optionally a larger planned denominator."""
    p = np.asarray(p)
    q = np.full(p.shape, np.nan)
    test = np.flatnonzero(np.isfinite(p))
    order = test[np.argsort(p[test])]
    n = len(order) if planned is None else planned
    assert n >= len(order)
    q[order] = np.minimum(1, np.minimum.accumulate(
        (n * p[order] / np.arange(1, len(order) + 1))[::-1])[::-1])
    return q


def membership_matrix(z, q, families):
    genome = z['query'].str.split('|', n=1, regex=False).str[0]
    row = q.index.get_indexer(genome)
    col = families.index.get_indexer(z.family)
    ok = (row >= 0) & (col >= 0)
    x = np.zeros((len(q), len(families)))
    x[row[ok], col[ok]] = 1
    return x


def carrier_variants(hits, q, families, ident, cov):
    eligible = hits.loc[(hits.identity >= ident) & (hits.qcov >= cov) & (hits.tcov >= cov)]
    orig = eligible.sort_values('bits', ascending=False, kind='quicksort').drop_duplicates('query')
    # Among equal scoring hits, a stable sort chooses the first line of the
    # archived MMseqs2 table, independently of platform sorting implementation.
    stable = eligible.sort_values('bits', ascending=False, kind='stable').drop_duplicates('query')
    gn = eligible['query'].str.split('|', n=1, regex=False).str[0]
    linked = eligible.loc[gn.isin(q.index)]
    at_max = linked.loc[linked.bits.eq(linked.groupby('query').bits.transform('max'))]
    ambiguous_queries = at_max.groupby('query').family.nunique().gt(1)
    ambiguous_queries = ambiguous_queries.index[ambiguous_queries]
    guaranteed = at_max.loc[~at_max['query'].isin(ambiguous_queries)]
    print(f'{len(ambiguous_queries)} ambiguously top-scoring linked queries of '
          f'{at_max["query"].nunique()}', flush=True)
    return [membership_matrix(z, q, families) for z in [orig, stable, guaranteed, at_max]]


def fit(q, x, legacy=False, draws=0):
    y = np.log(q.reported_ec_ms_cm.to_numpy())
    c = np.column_stack([
        np.ones(len(q)), pd.get_dummies(q.taxon, drop_first=True, dtype=float),
        q.completeness, q.contamination, np.log(q.length),
        q.pH.fillna(q.pH.median()), q.depth_cm.fillna(q.depth_cm.median()),
    ])
    U, s, _ = np.linalg.svd(c, full_matrices=False)
    U = U[:, s > s[0] * 1e-10]
    df_model = U.shape[1] + 1
    yr = y - U @ (U.T @ y)
    xr = x - U @ (U.T @ x)
    den = (xr**2).sum(0)
    b = xr.T @ yr / np.maximum(den, 1e-12)
    residual = yr[:, None] - xr * b
    groups = q['sample'].to_numpy()
    unique = np.unique(groups)
    g = len(unique)
    scores = np.stack([(xr[groups == u] * residual[groups == u]).sum(0)
                       for u in unique])
    correction = g / (g - 1)
    if not legacy:
        correction *= (len(q) - 1) / (len(q) - df_model)
    se = np.sqrt(correction * (scores**2).sum(0)) / np.maximum(den, 1e-12)
    count = x.sum(0).astype(int)
    valid = (count >= 10) & (len(q) - count >= 10) & (den > 1e-8) & (se > 0)
    p = np.full(x.shape[1], np.nan)
    p[valid] = 2 * stats.t.sf(np.abs(b[valid] / se[valid]), g - 1)
    crit = stats.t.ppf(.975, g - 1)
    out = pd.DataFrame(dict(
        carriers=count, tested=valid, log_reported_EC_difference=np.where(valid, b, np.nan),
        ci_low=np.where(valid, b - crit * se, np.nan), ci_high=np.where(valid, b + crit * se, np.nan),
        p=p, n_genomes=len(q), n_clusters=g, model_rank=df_model,
        carrier_clusters=np.stack([x[groups == u].any(0) for u in unique]).sum(0),
        noncarrier_clusters=np.stack([(x[groups == u] == 0).any(0) for u in unique]).sum(0),
    ))
    if draws:
        # Restricted wild cluster score sensitivity with Webb six-point weights.
        # It tests the zero contrast without refitting covariates on each draw.
        null_scores = np.stack([(xr[groups == u][:, valid] * yr[groups == u, None]).sum(0)
                                for u in unique])
        webb = np.array([-np.sqrt(1.5), -1, -np.sqrt(.5), np.sqrt(.5), 1, np.sqrt(1.5)])
        weights = np.random.default_rng(20261216).choice(webb, size=(draws, g))
        obs = np.abs(null_scores.sum(0)) / np.sqrt((null_scores**2).sum(0))
        v = (weights @ null_scores) / np.sqrt((weights**2) @ (null_scores**2))
        out.loc[valid, 'wild_score_p'] = (1 + (np.abs(v) >= obs - 1e-12).sum(0)) / (draws + 1)
    return out


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument('--hits', type=Path, default=HITS)
    a.add_argument('--out', type=Path, default=HERE / 'results')
    a.add_argument('--draws', type=int, default=9999)
    args = a.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    q = read(ARCHIVE / 'qaidam_recovery_join.tsv').set_index('genome')
    q = q.loc[q.reported_ec_ms_cm.gt(0) & q.completeness.notna() & q.contamination.notna()].copy()
    q['taxon'] = q.taxonomy.fillna('').str.extract(r'(f__[^;]*)', expand=False).fillna('missing')
    nonsingle = q.taxon.map(q.taxon.value_counts()).gt(1)
    families = read(ARCHIVE / 'qaidam_frozen_families.tsv').set_index('family')
    archived = read(ARCHIVE / 'qaidam_associations.tsv').set_index(['mode', 'family'])
    print(f'{len(q)} genomes, {q["sample"].nunique()} recovery samples, '
          f'{q.taxon.nunique()} taxonomic strata, {int((~nonsingle).sum())} singleton strata', flush=True)
    hits = read(args.hits, names=['query', 'family', 'identity', 'qcov', 'tcov', 'bits'],
                dtype={'query': 'string', 'family': 'category'})
    print(f'{len(hits)} hit records', flush=True)
    rows = []
    summaries = []
    influence = []
    examples = set(read(REVIEW / 'sorting_draft/results/environment/preselected_examples.tsv').family)
    for mode, ident, cov in MODES:
        x, deterministic, guaranteed, possible = carrier_variants(hits, q, families, ident, cov)
        ref = archived.loc[mode].reindex(families.index)
        legacy = fit(q, x, legacy=True)
        p_delta = np.abs(legacy.p.to_numpy() - ref.p.to_numpy())
        count_diffs = legacy.carriers.to_numpy() != ref.carriers.to_numpy()
        count_supported = ((ref.carriers.to_numpy() >= guaranteed.sum(0))
                           & (ref.carriers.to_numpy() <= possible.sum(0)))
        family_without_ties = np.all(guaranteed == possible, axis=0)
        np.testing.assert_array_equal(legacy.carriers[family_without_ties], ref.carriers[family_without_ties])
        np.testing.assert_allclose(legacy.p[family_without_ties & legacy.tested],
                                   ref.p.to_numpy()[family_without_ties & legacy.tested.to_numpy()], atol=1e-10)
        assert count_supported.all()
        print(f'{mode} archive check: {int(count_diffs.sum())} differing carrier counts; '
              f'all archived carrier counts within tied-hit bounds; '
              f'{int(family_without_ties.sum())} families with exactly recoverable memberships; '
              f'largest finite p-value delta including tied families {np.nanmax(p_delta):.5g}', flush=True)
        res = fit(q.loc[nonsingle], deterministic[nonsingle], draws=args.draws)
        ties = fit(q.loc[nonsingle], x[nonsingle])
        omitted_ties = fit(q.loc[nonsingle], guaranteed[nonsingle])
        res['archived_sort_carriers'] = ties.carriers
        res['archived_sort_p'] = ties.p
        res['omit_ambiguous_carriers'] = omitted_ties.carriers
        res['omit_ambiguous_p'] = omitted_ties.p
        res['archive_carriers_lower_bound'] = guaranteed.sum(0).astype(int)
        res['archive_carriers_upper_bound'] = possible.sum(0).astype(int)
        res['legacy_carriers'] = ref.carriers.to_numpy()
        res['legacy_p'] = np.where(ref.tested, ref.p, np.nan)
        res['recomputed_legacy_p'] = legacy.p
        res['legacy_q_tested_pooled'] = bh(res.legacy_p)
        res['legacy_q_planned_pooled'] = np.nan_to_num(bh(res.legacy_p, planned=len(ref)), nan=1)
        res['q_tested_pooled'] = bh(res.p)
        res['q_planned_pooled'] = bh(res.p, planned=len(ref))
        res['original_direction'] = ref.original_direction.to_numpy()
        res['direction_matches_km'] = np.where(res.tested & np.isfinite(res.original_direction),
            np.sign(res.log_reported_EC_difference) == res.original_direction, np.nan)
        res['family'] = families.index
        res['mode'] = mode
        res['marker'] = families.marker.to_numpy()
        for marker, group in res.groupby('marker'):
            res.loc[group.index, 'q_tested_group'] = bh(group.p)
            res.loc[group.index, 'q_tested_group_omit_ambiguous'] = bh(group.omit_ambiguous_p)
            res.loc[group.index, 'legacy_q_tested_group'] = bh(group.legacy_p)
            if args.draws:
                res.loc[group.index, 'wild_score_q_tested_group'] = bh(group.wild_score_p)
        append = res.q_tested_group.lt(.05) | res.family.isin(examples)
        for omitted in sorted(q['sample'].unique()):
            no_sample = q['sample'].ne(omitted)
            base = q.loc[no_sample]
            keep = no_sample & q.taxon.map(base.taxon.value_counts()).gt(1)
            reduced = fit(q.loc[keep], deterministic[keep][:, append])
            reduced['family'] = res.loc[append, 'family'].to_numpy()
            reduced['mode'] = mode
            reduced['omitted_recovery_sample'] = omitted
            influence.append(reduced)
        rows.append(res)
        for marker, group in res.groupby('marker'):
            tested = group.loc[group.tested]
            vals = dict(mode=mode, marker=marker, planned=len(group), tested=len(tested),
                        n_genomes=int(res.n_genomes.iloc[0]), n_clusters=int(res.n_clusters.iloc[0]),
                        model_rank=int(res.model_rank.iloc[0]))
            for test in ['q_tested_group', 'q_tested_group_omit_ambiguous', 'q_tested_pooled', 'q_planned_pooled',
                         'legacy_q_tested_group', 'legacy_q_tested_pooled', 'legacy_q_planned_pooled']:
                vals[f'{test}_min'] = group[test].min()
                vals[f'{test}_n_lt_05'] = int(group[test].lt(.05).sum())
            if args.draws:
                vals['wild_score_q_tested_group_min'] = group.wild_score_q_tested_group.min()
                vals['wild_score_q_tested_group_n_lt_05'] = int(group.wild_score_q_tested_group.lt(.05).sum())
            summaries.append(vals)
    pd.concat(rows, ignore_index=True).to_csv(args.out / 'qaidam_associations.tsv', sep='\t', index=False)
    pd.concat(influence, ignore_index=True).to_csv(
        args.out / 'qaidam_recovery_leave_one_out.tsv', sep='\t', index=False)
    pd.DataFrame(summaries).to_csv(args.out / 'qaidam_summary.tsv', sep='\t', index=False)
    print(pd.DataFrame(summaries).to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
