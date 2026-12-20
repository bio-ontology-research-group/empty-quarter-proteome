"""Test conductivity specificity in eastern Table 2 sodium/osmotic markers."""
import argparse
import gzip
import itertools
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist

sys.dont_write_bytecode = True
import environment as env
from environment import SpatialFit, covariates, read, weights
from qaidam import bh

HERE = Path(__file__).resolve().parent
TABLE_GROUPS = ('Sodium:proton exchangers', 'Mrp antiporter and complex I membrane subunits',
                'Sodium:calcium exchangers', 'BCCT transporters of compatible solutes',
                'Mechanosensitive channels')
ADDITIONAL_TARGETS = r'\b(?:Ectoine_synth|DUF4212|SSF)\b|\bectoine\b'
ION_OSMOTIC = (
    r'\b(?:Na_Ca_ex|Na_H_Exchanger|BCCT|Ectoine_synth|DUF4212|Na_sulph_symp|'
    r'SSF|SBF|Trk[AH]|Kdp[A-F]?|Msc[LSK]|Nha[A-Z]?|Mnh[A-G]|Pha[A-G]|'
    r'Mrp[A-G]|Opu[A-Z]|Bet[ABT]|CstA|Ars[AB]|CorA|Mgt[AE]|Nuo[HJKLMN]|'
    r'Sbt_?\w*|Osm[BCERY]|COX[1-3]|NADHdh|Cytochrome_CBB3|Cyt_c_ox\w*)\b'
    r'|\b(?-i:Na|K|Ca|Mg|H)\s*\+|Na-dependent bicarbonate'
    r'|antiport|osmo(?:tic|lyte|protect|regulat)|mechanosensitiv|compatible[ -]solute'
    r'|ectoine|glycine[ -]betaine|\bbetaine\b|choline.*transport'
    r'|\b(?:chloride|fluoride|magnesium|calcium|sodium|potassium|zinc|iron|metal|'
    r'cobalt|nickel|copper|manganese|proton|cation|anion|ion|arsenic|arsenical|'
    r'arsenate|arsenite|phosphate|sulfate|sulphate)\b.{0,28}'
    r'\b(?:transpor\w*|channel\w*|homeostasis|permease\w*|efflux|exchang\w*|'
    r'pump\w*|resistan\w*|porin\w*|uptake|export\w*|import\w*)\b'
    r'|\b(?:transpor\w*|channel\w*|permease\w*|efflux|exchang\w*|'
    r'pump\w*|porin\w*|uptake|export\w*|import\w*)\b.{0,28}'
    r'\b(?:chloride|fluoride|magnesium|calcium|sodium|potassium|zinc|iron|metal|'
    r'cobalt|nickel|copper|manganese|proton|cation|anion|ion|arsenic|arsenate|'
    r'arsenite|phosphate|sulfate|sulphate)\b'
)
BROAD_TRANSPORT = (
    r'\b(?:transport(?:er|ers|ing|ation)?|translocase|translocation|permeas\w*|'
    r'symport\w*|antiport\w*|uniport\w*|efflux|influx|porin\w*|'
    r'aquaporin\w*|channel\w*|exporter\w*|importer\w*|solute carrier\w*)\b'
    r'|\b(?:uptake|export|import) (?:system|protein|subunit|component)\b'
    r'|\b(?:ABC_tran\w*|BPD_transp\w*|ACR_tran\w*|MFS\w*|'
    r'TonB_dep_Rec|FecCD|E1-E2_ATPase|Cation_ATPase|P-type_ATPase|'
    r'RND|MATE|TctB|Dct[A-Z]|Dcu[A-Z]|CitMHS|SLC\w*|SMR|OEP|HlyD\w*|MMPL|'
    r'SBP_bac_\w*|Peripla_BP_\w*|Lactate_perm)\b'
    r'|(?:periplasmic|extracellular|substrate|solute)[ -]binding (?:protein|domain)'
    r'|\b(?:ABC|ATP-binding cassette)\b.{0,25}\bATP(?:ase|-binding)\b'
)


def configure(review, out):
    """Let the replacement script run in either the review or a sibling folder."""
    env.REVIEW = review
    env.UPSTREAM = review / 'sorting_draft'
    env.INPUTS = env.UPSTREAM / 'inputs'
    env.FROZEN = env.UPSTREAM / 'results'
    env.OUT = out


def locate_review():
    return next((p for p in [*HERE.parents, HERE.parents[1]]
                 if (p / 'sorting_draft/inputs/design.tsv').is_file()), None)


def source_labels(east, master):
    """Join all eastern family labels to available typed gene-level annotations."""
    families = set(east.index)
    catalogue = {}
    with gzip.open(env.INPUTS / 'og_annot.tsv.gz', 'rt') as handle:
        header = next(handle)
        assert header.startswith('og\t')
        for line in handle:
            family, _, fields = line.rstrip('\n').partition('\t')
            if family in families:
                assert family not in catalogue
                # Preserve all raw annotation fields. Some historical rows
                # have shifted description/domain positions in this file.
                catalogue[family] = fields.replace('\t', ' | ')
    assert catalogue.keys() == families
    eastern = east[['pfam', 'desc']].fillna('').astype(str).agg(' | '.join, axis=1)
    annotation = eastern + ' | ' + pd.Series(catalogue).reindex(east.index)
    products = read(master, usecols=['family', 'product', 'pfam', 'desc']).drop_duplicates()
    products = products.loc[products.family.isin(families)].copy()
    joined = products[['product', 'pfam', 'desc']].fillna('').astype(str).agg(' | '.join, axis=1)
    master_by_family = joined.groupby(products.family).agg(' | '.join)
    return eastern, annotation, master_by_family.reindex(east.index, fill_value=''), products


def find_markers(genomes, abundance, d, master, out):
    h = read(env.FROZEN / 'habitat_marker_candidates.tsv.gz')
    h = h.loc[h.variable.eq('km') & h.direction.eq('+') & h.rp_q.lt(.05) & h.rp_t.gt(0)]
    assert len(h) == 289 and h.family.is_unique
    ids, matrix = env.membership(genomes, set(h.family))
    h = h.set_index('family').loc[ids].copy()
    p = read(env.FROZEN / 'marker_biology/marker_function_groups.tsv').set_index('function')
    p = p.loc[list(TABLE_GROUPS)]
    east, catalogue, members, labels = source_labels(h, master)
    matches = pd.DataFrame({name: east.str.contains(row.pattern, regex=True)
                            for name, row in p.iterrows()})
    pd.testing.assert_series_equal(matches.sum().reindex(p.index).astype(int),
                                  p.east.astype(int), check_names=False)
    extra = east.str.contains(ADDITIONAL_TARGETS, case=False, regex=True)
    target = matches.any(axis=1) | extra
    assert target.sum() == 59
    assert not (target & east.str.contains(r'\bSBF\b.*arsenical.resistance', case=False)).any()

    flagged_catalogue_ion = catalogue.str.contains(ION_OSMOTIC, case=False, regex=True)
    flagged_member_ion = members.str.contains(ION_OSMOTIC, case=False, regex=True)
    flagged_catalogue_transport = catalogue.str.contains(BROAD_TRANSPORT, case=False, regex=True)
    flagged_member_transport = members.str.contains(BROAD_TRANSPORT, case=False, regex=True)
    # The extra family vocabulary from the complete Table 2 source is part
    # of the exclusion even where a particular marker is outside the targets.
    known_other_transport_groups = ['Potassium uptake (Trk, Kdp)', 'Siderophore ABC permeases (FecCD)',
        'RND efflux pump components', 'TonB-dependent receptors',
        'ABC permeases of binding-protein-dependent uptake']
    f0 = read(env.FROZEN / 'marker_biology/marker_function_groups.tsv').set_index('function')
    flagged_table_ion = east.str.contains(f0.at['Potassium uptake (Trk, Kdp)', 'pattern'], regex=True)
    flagged_table_transport = east.str.contains('|'.join(f0.loc[known_other_transport_groups, 'pattern']),
                                               regex=True)
    ion_clean = ~(target | flagged_catalogue_ion | flagged_member_ion | flagged_table_ion)
    broad_clean = (ion_clean & ~flagged_catalogue_transport & ~flagged_member_transport
                   & ~flagged_table_transport)
    audit = pd.concat([h[['pfam', 'desc']], matches], axis=1).assign(
        extra_target=extra, target=target, master_family_covered=members.ne(''),
        broad_catalogue_transport=flagged_catalogue_transport,
        broad_master_transport=flagged_member_transport, table_transport=flagged_table_transport,
        catalogue_ion_osmotic=flagged_catalogue_ion, master_ion_osmotic=flagged_member_ion,
        table_ion_osmotic=flagged_table_ion, ion_only_pool=ion_clean, broad_clean_pool=broad_clean,
        catalogue_labels=catalogue)
    audit.to_csv(out / 'conductivity_marker_audit.tsv', sep='\t')
    labels.to_csv(out / 'conductivity_master_labels.tsv.gz', sep='\t', index=False)
    print(f'{len(h)} east markers, {target.sum()} targets, {members.ne("").sum()} families with '
          f'available master annotations, {ion_clean.sum()} ion/osmotic-clean controls, '
          f'{broad_clean.sum()} broad transporter-clean controls', flush=True)
    y = (matrix.T @ abundance.T).T
    wt = weights(d)
    h['mean_carrier_fraction'] = np.average(y, weights=wt, axis=0)
    h['carrier_fraction_sd'] = np.sqrt(np.average(
        (y - h.mean_carrier_fraction.to_numpy())**2, weights=wt, axis=0))
    assert h.carrier_fraction_sd.gt(0).all()
    return h, matrix, y, target, ion_clean, broad_clean


def match_controls(h, eligible, target, metric='euclidean'):
    # Screen statistic, carrier prevalence and phylum concentration are
    # matched without using the environmental regression outcome.
    feats = np.column_stack([np.log1p(h.species), np.log1p(h.genera), h.screen_t,
                             h.top_phylum_share, np.log10(h.mean_carrier_fraction)])
    feats = (feats - feats.mean(0)) / feats.std(0)
    t = np.flatnonzero(target.to_numpy())
    pool = np.flatnonzero(eligible.to_numpy())
    assert len(pool) >= len(t) and not np.intersect1d(t, pool).size
    if metric == 'mahalanobis':
        d = cdist(feats[t], feats[pool], metric=metric, VI=np.linalg.pinv(np.cov(feats.T)))
    else:
        d = cdist(feats[t], feats[pool])
    different_phylum = h.top_phylum.to_numpy()[t, None] != h.top_phylum.to_numpy()[pool]
    rr, cc = linear_sum_assignment(d + 2 * different_phylum)
    return t[rr], pool[cc], d[rr, cc], ~different_phylum[rr, cc]


def block_score_check(fit, y):
    yw = y * fit.w[:, None]
    yr = yw - fit.q @ (fit.q.T @ yw)
    scores = np.stack([fit.xr[fit.block == b] @ yr[fit.block == b] for b in fit.groups])
    flips = np.array(list(itertools.product([1, -1], repeat=len(fit.groups))))
    obs = np.abs(scores.sum(0))
    return (np.abs(flips @ scores) >= obs - 1e-10).mean(0)


def fit_exposures(d, outcomes, labels):
    knots = np.quantile(d.groupby('site').transect_km.mean(), [0, .2, .4, .6, .8, 1])
    basic = covariates(d, knots)
    general = np.ones(len(d), dtype=bool)
    conditions = {
        'spatial_spline': (general, basic, 'log_ec'),
        'spatial_spline_layer_matched': (general, basic, 'layer_log_ec'),
        'spatial_spline_block_fe': (general, covariates(d, knots, block_fe=True), 'log_ec'),
        'spatial_spline_with_site_pH': (d.site_ph.notna(), np.column_stack([basic, d.site_ph]), 'log_ec'),
        'spatial_spline_bulk_libraries': (d.compartment.ne('RootAdjacent'), basic, 'log_ec'),
        'spatial_spline_bulk_layer_matched': (d.compartment.ne('RootAdjacent'), basic, 'layer_log_ec'),
        'spatial_spline_without_megabarchans': (d.without_megabarchans, basic, 'log_ec'),
    }
    result = []
    predicts = []
    for model, (keep, design, ec_col) in conditions.items():
        obs = d.loc[keep]
        f = SpatialFit(obs[ec_col].to_numpy(), design[keep], weights(obs), obs.block.to_numpy())
        b, lo, hi, p = f.test(outcomes[keep])
        result.append(pd.DataFrame(dict(model=model, outcome=labels, slope_per_tenfold_ec=b,
            ci_low=lo, ci_high=hi, p=p, spatial_score_flip_p=block_score_check(f, outcomes[keep]),
            samples=len(obs), sites=obs.site.nunique(), spatial_blocks=len(f.groups),
            ec_residual_variance_fraction=f.residual_fraction)))
        if model == 'spatial_spline':
            delta, coef = f.predict(outcomes[keep], obs)
            for i, block in enumerate(f.groups):
                predicts.append(pd.DataFrame(dict(outcome=labels, block=block,
                                                  mse_improvement=delta[i], slope=coef[i])))
    tab = pd.concat(result, ignore_index=True)
    # Unstandardized percentage points are a second scale of group outcomes.
    independent = ~tab.outcome.str.endswith('_points')
    for mdl, block in tab.loc[independent].groupby('model'):
        tab.loc[block.index, 'bh_within_model'] = bh(block.p)
    return tab, pd.concat(predicts, ignore_index=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--review', type=Path)
    parser.add_argument('--out', type=Path, default=HERE / 'results')
    parser.add_argument('--master-products', type=Path)
    args = parser.parse_args()
    review = (args.review or locate_review()).resolve()
    out = args.out.resolve()
    out.mkdir(exist_ok=True, parents=True)
    configure(review, out)
    master = args.master_products
    if master is None:
        candidates = [review / 'revision/inputs/eastern_master_genes.tsv.gz',
                      review / 'revision/products/evidence/master_products.tsv.gz']
        master = next((p for p in candidates if p.exists()), None)
        if master is None:
            parser.error('Supply --master-products or the archived conductivity master-label subset.')
    d, genomes, abundance = env.load()
    ec = read(review / 'revision/inputs/conductivity_by_site.tsv').set_index('site')
    assert len(ec) == 60 and ec.index.is_unique
    assert ec[['ec_site_uS_cm', 'ec_surface_uS_cm', 'ec_subsurface_uS_cm']].gt(0).all().all()
    assert np.max(np.abs(np.log10(ec.ec_site_uS_cm) - ec.log10_ec_site)) < .001
    d['log_ec'] = np.log10(d.site.map(ec.ec_site_uS_cm))
    surface = np.log10(d.site.map(ec.ec_surface_uS_cm))
    deep = np.log10(d.site.map(ec.ec_subsurface_uS_cm))
    d['layer_log_ec'] = np.select([d.compartment.eq('Surface'), d.compartment.eq('Deep')],
                                  [surface, deep], default=(surface + deep) / 2)
    d['site_ph'] = d.site.map(d.groupby('site').pH.mean())
    d['without_megabarchans'] = ~d.site.map(ec.dune_field).str.contains('megabarchan', case=False)
    assert d.log_ec.notna().all()
    h, membership, y, target, ion, broad = find_markers(genomes, abundance, d, master, out)
    examples = read(env.FROZEN / 'loci_figure_families.tsv')
    example_ids, example_matrix = env.membership(genomes, set(examples.focal_family))
    assert len(example_ids) == len(examples) == 3
    example_labels = examples.set_index('focal_family').loc[example_ids].label.tolist()
    example_abundance = 100 * (example_matrix.T @ abundance.T).T
    names = h.index.to_numpy()
    standardized = (y - h.mean_carrier_fraction.to_numpy()) / h.carrier_fraction_sd.to_numpy()
    outcomes = ['sodium_osmotic', 'matched_east_markers', 'matched_difference',
                'sodium_osmotic_points', 'matched_east_markers_points', 'matched_difference_points',
                *example_labels]
    schemes = {
        'broad_primary': (broad, 'euclidean'),
        'ion_osmotic_only': (ion, 'euclidean'),
        'broad_mahalanobis': (broad, 'mahalanobis'),
    }
    pairs = []
    effects = []
    prediction = []
    overlap = []
    for scheme, (eligible, metric) in schemes.items():
        t, c, distance, exact_phylum = match_controls(h, eligible, target, metric)
        match = pd.DataFrame(dict(scheme=scheme, sodium_osmotic_family=names[t], control_family=names[c],
            match_distance=distance, same_top_phylum=exact_phylum))
        for name in ['species', 'genera', 'top_phylum', 'top_phylum_share', 'screen_t', 'mean_carrier_fraction',
                     'pfam', 'desc']:
            match[f'target_{name}'] = h[name].iloc[t].to_numpy()
            match[f'control_{name}'] = h[name].iloc[c].to_numpy()
        pairs.append(match)
        a0, a1 = standardized[:, t].mean(1), standardized[:, c].mean(1)
        b0, b1 = 100 * y[:, t].mean(1), 100 * y[:, c].mean(1)
        response = np.column_stack([a0, a1, a0 - a1, b0, b1, b0 - b1, example_abundance])
        tab, pred = fit_exposures(d, response, outcomes)
        effects.append(tab.assign(scheme=scheme))
        prediction.append(pred.assign(scheme=scheme))
        carriers_t = np.asarray(membership[:, t].sum(1)).ravel() > 0
        carriers_c = np.asarray(membership[:, c].sum(1)).ravel() > 0
        shared = np.sum(carriers_t & carriers_c)
        union = np.sum(carriers_t | carriers_c)
        overlap.append(dict(scheme=scheme, n_targets=len(t), n_control_pool=eligible.sum(),
            n_controls=len(c), same_top_phylum=exact_phylum.sum(), target_carriers=carriers_t.sum(),
            control_carriers=carriers_c.sum(), shared_carriers=shared, union_carriers=union,
            carrier_jaccard=shared / union))
    matches = pd.concat(pairs, ignore_index=True)
    primary = set(matches.loc[matches.scheme.eq('broad_primary'), 'control_family'])
    for row in overlap:
        row['controls_shared_with_primary'] = len(set(
            matches.loc[matches.scheme.eq(row['scheme']), 'control_family']) & primary)
    matches.to_csv(out / 'conductivity_matched_markers.tsv', sep='\t', index=False)
    pd.concat(effects, ignore_index=True).to_csv(out / 'conductivity_model_effects.tsv', sep='\t', index=False)
    pd.concat(prediction, ignore_index=True).to_csv(out / 'conductivity_heldout_blocks.tsv', sep='\t', index=False)
    pd.DataFrame(overlap).to_csv(out / 'conductivity_match_summary.tsv', sep='\t', index=False)
    print(pd.DataFrame(overlap).to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
