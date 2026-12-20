#!/usr/bin/env python3
"""Match conductivity targets to screen-testable nonmarkers and replay the spatial models."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parents[1]
if not (REVIEW / 'sorting_draft/inputs').is_dir():
    REVIEW = REVIEW / 'review-proteome-neon-20261216'


def join_conductivity(d, ec):
    ec = ec.set_index('site')
    assert len(ec) == 60 and ec.index.is_unique and ec[['ec_site_uS_cm', 'ec_surface_uS_cm', 'ec_subsurface_uS_cm']].gt(0).all().all()
    d['log_ec'] = np.log10(d.site.map(ec.ec_site_uS_cm))
    surface = np.log10(d.site.map(ec.ec_surface_uS_cm))
    deep = np.log10(d.site.map(ec.ec_subsurface_uS_cm))
    d['layer_log_ec'] = np.select([d.compartment.eq('Surface'), d.compartment.eq('Deep')],
                                 [surface, deep], default=(surface + deep) / 2)
    d['site_ph'] = d.site.map(d.groupby('site').pH.mean())
    d['without_megabarchans'] = ~d.site.map(ec.dune_field).str.contains('megabarchan', case=False)
    assert d.log_ec.notna().all()


def match(cohort, composition, target, control, screen_match):
    cols = ['species', 'genus_units', 'mean_carrier_fraction']
    features = np.log(cohort[cols].to_numpy())
    if screen_match:
        features = np.column_stack([features, cohort.screen_t.to_numpy()])
    features = (features - features[control].mean(0)) / features[control].std(0)
    distance = cdist(features[target], features[control], metric='sqeuclidean')
    # Squared Hellinger distance for the complete carrier phylum distribution.
    root = np.sqrt(composition)
    phylum_distance = cdist(root[target], root[control], metric='sqeuclidean') / 2
    tip = cohort.top_phylum.to_numpy()
    differs = tip[target, None] != tip[control]
    row, col = linear_sum_assignment(distance + 4 * phylum_distance + 10 * differs)
    return target[row], control[col], np.sqrt(distance[row, col]), np.sqrt(phylum_distance[row, col]), ~differs[row, col]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--review', type=Path, default=REVIEW)
    parser.add_argument('--out', type=Path, default=HERE / 'results')
    args = parser.parse_args()
    review = args.review.resolve()
    out = args.out.resolve()
    out.mkdir(exist_ok=True, parents=True)
    sys.path.insert(0, str(review / 'revision/environment'))
    import conductivity as c
    import environment as env

    def read(path, **kw):
        return pd.read_table(review / path, **kw)

    def write(frame, name):
        frame.to_csv(out / name, sep='\t', index=False)

    c.configure(review, out)
    d, genomes, abundance = env.load()
    join_conductivity(d, read('revision/inputs/conductivity_by_site.tsv'))
    frozen_target = read('revision/environment/results/conductivity_marker_audit.tsv', usecols=['family', 'target'])
    target_ids = set(frozen_target.loc[frozen_target.target, 'family'])
    assert len(target_ids) == 59
    primary = read('revision/habitat_tests_by_family.tsv.gz', usecols=['family', 't_km', 'q_km', 'habitat_marker_any'])
    primary = primary.set_index('family')
    assert primary.index.is_unique and primary.loc[list(target_ids), 'habitat_marker_any'].all()
    valid = np.isfinite(primary.t_km) & np.isfinite(primary.q_km)
    nonmarker = valid & ~primary.habitat_marker_any
    control_ids = set(primary.index[nonmarker])
    assert not target_ids & control_ids
    ids, membership = env.membership(genomes, target_ids | control_ids, minimum=1)
    represented = set(ids)
    assert target_ids | control_ids == represented
    control = np.flatnonzero(np.isin(ids, list(control_ids)))
    target = np.flatnonzero(np.isin(ids, list(target_ids)))
    assert len(control) == len(represented & control_ids)
    taxonomy = read('sorting_draft/inputs/taxonomy_r232.tsv', index_col='genome').loc[genomes]
    lineage = taxonomy.canonical_gtdb_r232_classification
    phylum = lineage.str.extract(r'(?:^|;)p__([^;]*)')[0].fillna('')
    genus = lineage.str.extract(r'(?:^|;)g__([^;]*)')[0].fillna('')
    genus = genus.where(genus.ne(''), 'sp:' + genus.index)
    genus_codes = pd.factorize(genus)[0]
    genus_units = np.fromiter((len(set(genus_codes[membership.indices[a:b]]))
                               for a, b in zip(membership.indptr[:-1], membership.indptr[1:])), dtype=int, count=len(ids))
    species = membership.getnnz(axis=0)
    one_hot = pd.get_dummies(phylum, dtype=float)
    composition = (membership.T @ one_hot.to_numpy()) / species[:, None]
    np.testing.assert_allclose(composition.sum(1), 1.)
    carrier_means = np.asarray(membership.T @ np.average(abundance, axis=0, weights=env.weights(d))).ravel()
    if not (carrier_means[target] > 0).all():
        raise ValueError('A fixed conductivity target has zero mean observed abundance')
    observed = carrier_means[control] > 0
    control = control[observed]
    choices = np.r_[target, control]
    if len(choices) != len(ids):
        membership = membership[:, choices]
        ids, species, genus_units, composition, carrier_means = [arr[choices] for arr in (ids, species, genus_units, composition, carrier_means)]
        target = np.arange(len(target))
        control = np.arange(len(target), len(ids))
    cohort = pd.DataFrame({'family': ids, 'species': species, 'genus_units': genus_units,
                           'top_phylum': one_hot.columns.to_numpy()[composition.argmax(axis=1)],
                           'top_phylum_share': composition.max(1), 'mean_carrier_fraction': carrier_means,
                           'screen_t': primary.loc[ids, 't_km'].to_numpy()})
    write(pd.DataFrame([{'screen_testable': int(valid.sum()), 'screen_testable_nonmarkers': len(control_ids),
                         'nonmarkers_with_any_soil_carriers': len(represented & control_ids),
                         'eligible_controls_nonzero_mean_abundance': len(control), 'fixed_sodium_targets': len(target)}]), 'universe.tsv')
    labels = ['sodium_osmotic', 'matched_nonmarkers', 'matched_difference',
              'sodium_osmotic_points', 'matched_nonmarkers_points', 'matched_difference_points']
    pairs, all_effects, all_predict, diagnostics = [], [], [], []
    for scheme, match_screen in [('prevalence_and_phylum', False), ('also_match_east_screen', True)]:
        t, k, distance, phylum_distance, same = match(cohort, composition, target, control, match_screen)
        assert len(t) == len(set(t)) == len(k) == len(set(k)) == 59
        pair = pd.DataFrame({'scheme': scheme, 'sodium_osmotic_family': ids[t], 'control_family': ids[k],
                             'scaled_prevalence_distance': distance, 'carrier_phylum_hellinger_distance': phylum_distance,
                             'same_top_phylum': same})
        for col in cohort.columns.drop('family'):
            pair[f'target_{col}'] = cohort[col].iloc[t].to_numpy()
            pair[f'control_{col}'] = cohort[col].iloc[k].to_numpy()
        pairs.append(pair)
        y = (membership[:, np.r_[t, k]].T @ abundance.T).T
        centers = np.average(y, weights=env.weights(d), axis=0)
        deviations = np.sqrt(np.average((y - centers)**2, weights=env.weights(d), axis=0))
        assert (deviations > 0).all()
        standardized = (y - centers) / deviations
        sd_target, sd_control = [x.mean(1) for x in np.split(standardized, 2, axis=1)]
        pct_target, pct_control = [100 * x.mean(1) for x in np.split(y, 2, axis=1)]
        outcomes = np.column_stack([sd_target, sd_control, sd_target - sd_control,
                                    pct_target, pct_control, pct_target - pct_control])
        models, predict = c.fit_exposures(d, outcomes, labels)
        all_effects.append(models.assign(scheme=scheme))
        all_predict.append(predict.assign(scheme=scheme))
        carrier_t = np.asarray(membership[:, t].sum(1)).ravel() > 0
        carrier_c = np.asarray(membership[:, k].sum(1)).ravel() > 0
        shared, union = int((carrier_t & carrier_c).sum()), int((carrier_t | carrier_c).sum())
        diagnostics.append(dict(scheme=scheme, pairs=len(t), same_top_phylum=int(same.sum()),
                                target_carriers=int(carrier_t.sum()), control_carriers=int(carrier_c.sum()),
                                shared_carriers=shared, union_carriers=union, carrier_jaccard=shared / union,
                                median_pair_hellinger=float(np.median(phylum_distance)),
                                median_target_species=float(np.median(cohort.species.iloc[t])),
                                median_control_species=float(np.median(cohort.species.iloc[k])),
                                median_target_screen_t=float(np.median(cohort.screen_t.iloc[t])),
                                median_control_screen_t=float(np.median(cohort.screen_t.iloc[k]))))
    matches = pd.concat(pairs, ignore_index=True)
    assert not set(matches.control_family) & target_ids and set(matches.control_family) <= control_ids
    models = pd.concat(all_effects, ignore_index=True)
    old = read('revision/environment/results/conductivity_model_effects.tsv')
    target_outcomes = ['sodium_osmotic', 'sodium_osmotic_points']
    comparator = old[old.scheme.eq('broad_primary') & old.outcome.isin(target_outcomes)]
    for _, run in models.groupby('scheme'):
        compared = run[run.outcome.isin(target_outcomes)].merge(comparator, on=['model', 'outcome'], validate='one_to_one')
        assert len(compared) == 14
        for column in ['slope_per_tenfold_ec', 'spatial_score_flip_p']:
            np.testing.assert_allclose(compared[column + '_x'], compared[column + '_y'], rtol=1e-8, atol=1e-10)
    write(matches, 'matches.tsv')
    write(models, 'model_effects.tsv')
    write(pd.concat(all_predict, ignore_index=True), 'heldout_blocks.tsv')
    write(pd.DataFrame(diagnostics), 'match_diagnostics.tsv')
    print(pd.DataFrame(diagnostics).to_string(index=False), flush=True)
    print(models.loc[models.model.eq('spatial_spline'), ['scheme', 'outcome', 'slope_per_tenfold_ec', 'ci_low', 'ci_high', 'spatial_score_flip_p']].to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
