#!/usr/bin/env python3
"""Stratify frozen neighbour calls by assigned GTDB genus coverage."""
import argparse
import gzip
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parents[1]
if not (REVIEW / 'sorting_draft/inputs').is_dir():
    REVIEW = REVIEW / 'review-proteome-neon-20261216'
THRESHOLDS = {'permissive': (1, .7), 'strict': (2, .9)}
TAXONOMY = 'sorting_draft/inputs/taxonomy_r232.tsv'
CARRIERS = 'sorting_draft/inputs/og_by_species.tsv.gz'


def taxonomy_summary(read):
    tax = read(TAXONOMY, index_col='genome')
    assert tax.index.is_unique
    classification = tax.canonical_gtdb_r232_classification
    tax['genus'] = classification.str.extract(r'(?:^|;)g__([^;]*)')[0].fillna('')
    tax['gtdb_family'] = classification.str.extract(r'(?:^|;)f__([^;]*)')[0].fillna('')
    tally = (pd.DataFrame({'genomes': [len(tax)], 'genomes_without_assigned_genus': [tax.genus.eq('').sum()],
                           'distinct_assigned_genera': [tax.loc[tax.genus.ne(''), 'genus'].nunique()]}))
    return tax, tally


def carrier_summary(path, taxa, required):
    genus = taxa.genus.to_dict()
    gtdb_family = taxa.gtdb_family.to_dict()
    records = []
    with gzip.open(path, 'rt') as source:
        for line in source:
            og, dark, members = line.rstrip('\n').split('\t')
            if og not in required:
                continue
            genomes = set(members.split(','))
            genus_ids = {genus[genome] for genome in genomes if genus.get(genome)}
            assigned_carriers = sum(bool(genus.get(genome)) for genome in genomes)
            family_ids = {gtdb_family[genome] for genome in genomes if gtdb_family.get(genome)}
            family_carriers = sum(bool(gtdb_family.get(genome)) for genome in genomes)
            records.append((og, len(genomes), assigned_carriers, len(genus_ids), family_carriers, len(family_ids),
                            sum(genome not in genus for genome in genomes), dark == '1'))
    columns = ['og', 'carrier_genomes', 'genus_assigned_carriers', 'assigned_genera', 'gtdb_family_assigned_carriers', 'assigned_gtdb_families',
               'carriers_without_taxonomy', 'carrier_sequence_dark']
    table = pd.DataFrame.from_records(records, columns=columns).set_index('og')
    assert table.index.is_unique and set(table.index) == required
    table['genus_unassigned_carriers'] = table.carrier_genomes - table.genus_assigned_carriers
    table['recounted_units_with_genome_fallback'] = table.assigned_genera + table.genus_unassigned_carriers
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--review', type=Path, default=REVIEW)
    parser.add_argument('--out', type=Path, default=HERE / 'results')
    opts = parser.parse_args()
    opts.out.mkdir(exist_ok=True, parents=True)

    def read(path, **kwargs):
        return pd.read_table(opts.review / path, keep_default_na=False, **kwargs)

    def write(frame, name):
        frame.to_csv(opts.out / name, sep='\t', index=False,
                     compression={'method': 'gzip', 'mtime': 0} if name.endswith('.gz') else None)

    tax, tax_counts = taxonomy_summary(read)
    annot = read('revision/annotations/reconciled_families.tsv.gz', index_col='og',
                 usecols=['og', 'cog', 'sequence_dark', 'release_unassigned', 'n_genera'])
    calls = read('revision/neighbour_calls_by_family.tsv.gz', index_col='og')
    assert calls.index.is_unique and calls.index.isin(annot.index).all()
    calls = calls.drop(columns=['assigned_genera','genus_unassigned_carriers','all_carriers_assigned'],errors='ignore')
    calls = calls.rename(columns={'permissive': 'published_permissive', 'strict': 'published_strict',
                                  'release_unassigned': 'published_release_unassigned'})
    calls = calls.join(annot, validate='1:1')
    calls['known_single_cog'] = calls.cog.str.len().eq(1) & calls.true.ne('') & ~calls.sequence_dark
    assert calls.loc[calls.known_single_cog, 'cog'].eq(calls.loc[calls.known_single_cog, 'true']).all()
    assert calls.release_unassigned.eq(calls.published_release_unassigned).all()
    assert (calls[['known_single_cog', 'release_unassigned', 'sequence_dark']].sum(axis=1) <= 1).all()
    calls = calls.loc[calls[['known_single_cog', 'release_unassigned', 'sequence_dark']].any(axis=1)].copy()
    for rule, (weight, share) in THRESHOLDS.items():
        calls[rule] = calls.f.ge(weight) & calls.share.ge(share)
        assert (calls[rule] & calls.release_unassigned).eq(calls[f'published_{rule}']).all()
    carriers = carrier_summary(opts.review / CARRIERS, tax, set(calls.index))
    calls = calls.join(carriers, validate='1:1')
    assert calls.sequence_dark.eq(calls.carrier_sequence_dark).all()
    calls['units_match_producer'] = calls.recounted_units_with_genome_fallback.eq(calls.n_genera)
    assert calls.units_match_producer.all()
    calls['correct'] = calls.pcat.eq(calls.true).where(calls.known_single_cog)
    markers = read('revision/biology/results/all_marker_calls.tsv.gz', usecols=['family', 'analysis'])
    marker_set = set(markers.loc[markers.analysis.eq('original'), 'family'])
    calls['habitat_marker'] = calls.index.isin(marker_set)
    calls['all_carriers_assigned'] = calls.genus_unassigned_carriers.eq(0)
    calls['no_assigned_genus'] = calls.assigned_genera.eq(0)
    classes = ('known_single_cog', 'release_unassigned', 'sequence_dark')
    stats = []
    for cohort in classes:
        full = calls[calls[cohort]]
        strata = {
            'all': full.index,
            'at_least_5_assigned_genera': full.index[full.assigned_genera.ge(5)],
            'fewer_than_5_assigned_genera': full.index[full.assigned_genera.lt(5)],
            'all_carriers_genus_assigned': full.index[full.all_carriers_assigned],
            'at_least_5_assigned_genera_and_all_carriers_genus_assigned': full.index[full.assigned_genera.ge(5) & full.all_carriers_assigned],
            'no_assigned_genus': full.index[full.no_assigned_genus],
            'one_assigned_gtdb_family': full.index[full.assigned_gtdb_families.eq(1)],
            'all_carriers_in_one_assigned_gtdb_family': full.index[full.assigned_gtdb_families.eq(1) & full.gtdb_family_assigned_carriers.eq(full.carrier_genomes)],
            'multiple_assigned_gtdb_families': full.index[full.assigned_gtdb_families.gt(1)],
        }
        for rule in THRESHOLDS:
            total_calls = full[rule].sum()
            for stratum, ids in strata.items():
                eligible = full.loc[ids]
                selected = eligible[eligible[rule]]
                accuracy = selected.correct.mean() if cohort == 'known_single_cog' and len(selected) else None
                stats.append(dict(cohort=cohort, rule=rule, stratum=stratum, families_with_any_vote=len(eligible),
                                  calls=len(selected), fraction_of_rule_calls=len(selected) / total_calls,
                                  correct=selected.correct.sum() if cohort == 'known_single_cog' else None,
                                  accuracy=accuracy, called_habitat_markers=int(selected.habitat_marker.sum())))
    summary = pd.DataFrame(stats)
    aggregate = summary[summary.stratum.eq('all')].set_index(['cohort', 'rule'])
    assert aggregate.loc[('release_unassigned', 'permissive'), ['calls', 'called_habitat_markers']].tolist() == [6178, 10]
    assert aggregate.loc[('release_unassigned', 'strict'), ['calls', 'called_habitat_markers']].tolist() == [772, 1]
    assert aggregate.loc[('sequence_dark', 'permissive'), 'calls'] == 417
    assert aggregate.loc[('sequence_dark', 'strict'), 'calls'] == 69
    call_rows = calls.loc[calls.permissive].reset_index()
    write(tax_counts, 'taxonomy_summary.tsv')
    write(summary, 'summary.tsv')
    write(call_rows, 'call_evidence.tsv.gz')
    write(call_rows[call_rows.habitat_marker], 'marker_intersections.tsv')
    print(tax_counts.to_string(index=False), flush=True)
    print(f'{calls.units_match_producer.sum()} of {len(calls)} vote-eligible family unit counts match the archive.', flush=True)
    print(summary.to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
