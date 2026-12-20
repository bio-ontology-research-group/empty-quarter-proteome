#!/usr/bin/env python3
"""Recount assigned-genus neighbour votes on families with complete local windows."""
import argparse
from collections import Counter
import gzip
from itertools import combinations
import math
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REVIEW = HERE.parents[1]
if not (REVIEW / 'sorting_draft/inputs').is_dir():
    REVIEW = REVIEW / 'review-proteome-neon-20261216'
RULES = {'permissive': (1, .7), 'strict': (2, .9)}
TAXONOMY = 'sorting_draft/inputs/taxonomy_r232.tsv'
CARRIERS = 'sorting_draft/inputs/og_by_species.tsv.gz'
LOCI = 'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz'
ANNOT = 'revision/annotations/reconciled_families.tsv.gz'


def count_carriers(path, wanted, genera):
    counts = []
    with gzip.open(path, 'rt') as source:
        for line in source:
            family, _, carriers = line.rstrip('\n').split('\t')
            if family in wanted:
                genomes = set(carriers.split(','))
                assigned = {genera[genome] for genome in genomes if genome in genera}
                n_named = len(assigned)
                n_legacy = n_named + sum(genome not in genera for genome in genomes)
                counts.append((family, n_named, n_legacy, len(genomes)))
    result = pd.DataFrame(counts, columns=['family', 'named_units', 'legacy_units', 'genomes']).set_index('family')
    assert result.index.is_unique and set(result.index) == wanted
    return result


def classify(counts, unit_count):
    total = sum(counts.values())
    if not counts or unit_count < 5:
        return ('', '')
    winner, best = min(counts.items(), key=lambda item: (-item[1], item[0]))
    return tuple(winner if best >= weight * unit_count and best >= agreement * total else ''
                 for weight, agreement in RULES.values())


def evaluate_partners(rows, unit_count, categories):
    ranked = rows.sort_values(['count', 'family'], ascending=[False, True])
    chosen = ranked.head(12)
    observed_tie = len(ranked) > len(chosen) and chosen['count'].iloc[-1] == ranked['count'].iloc[len(chosen)]
    def tally(pairs):
        weighted = pairs.loc[pairs['count'].ge(3)].assign(category=pairs.family.map(categories)).dropna(subset='category')
        return Counter(weighted.groupby('category')['count'].sum().to_dict())
    original = classify(tally(chosen), unit_count)
    admitted = int(chosen['count'].ge(3).sum())
    if not observed_tie or chosen['count'].iloc[-1] < 3 or unit_count < 5:
        return original, [original], admitted, 1
    cut = int(chosen['count'].iloc[-1])
    fixed = ranked[ranked['count'].gt(cut)]
    tied = ranked[ranked['count'].eq(cut)].family.to_list()
    slots = 12 - len(fixed)
    choices = math.comb(len(tied), slots)
    if choices > 200000:
        raise ValueError(f'Too many tied partner choices ({choices})')
    fixed_votes = tally(fixed)
    outcomes = set()
    for selection in combinations(tied, slots):
        votes = fixed_votes.copy()
        for family in selection:
            if family in categories:
                votes[categories[family]] += cut
        outcomes.add(classify(votes, unit_count))
    return original, sorted(outcomes), admitted, choices


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--review', type=Path, default=REVIEW)
    parser.add_argument('--out', type=Path, default=HERE / 'results')
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    def read(path, **kwargs):
        return pd.read_table(args.review / path, keep_default_na=False, **kwargs)

    def write(frame, filename):
        frame.to_csv(args.out / filename, sep='\t', index=False)

    taxonomy = read(TAXONOMY, index_col='genome').canonical_gtdb_r232_classification
    tax_genera = taxonomy.str.extract(r'(?:^|;)g__([^;]*)')[0].fillna('')
    named = tax_genera[tax_genera.ne('')].to_dict()
    legacy = {genome: genus if genus else 'sp:' + genome for genome, genus in tax_genera.items()}
    loci = read(LOCI, usecols=['focal_family', 'genome', 'offset', 'gene', 'family'])
    center = loci.loc[loci.offset.eq(0)]
    focal = set(center.focal_family)
    assert center.focal_family.eq(center.family).all() and center.gene.is_unique
    tally = read(ANNOT, usecols=['og', 'members', 'n_genera', 'sequence_dark', 'release_unassigned', 'cog'], index_col='og')
    focal_counts = center.groupby('family').gene.size()
    assert focal_counts.eq(tally.loc[focal_counts.index, 'members']).all()
    contrasts = read('revision/convergence.tsv', usecols=['family'])
    assert focal == set(contrasts.family)
    core = loci[loci.offset.abs().between(1, 3) & loci.focal_family.ne(loci.family)].copy()
    units = count_carriers(args.review / CARRIERS, focal, named)
    assert units.loc[focal_counts.index, 'genomes'].eq(center.groupby('focal_family').genome.nunique()).all()
    assert units.loc[focal_counts.index, 'legacy_units'].eq(tally.loc[focal_counts.index, 'n_genera']).all()
    products = read('revision/products/evidence/master_products.tsv.gz', usecols=['genome', 'gene', 'family'])
    eastern = read('revision/inputs/eastern_master_genes.tsv.gz', usecols=['genome', 'gene', 'family'])
    gene_archive = pd.concat([loci[['genome', 'gene', 'family']], products, eastern]).drop_duplicates()
    assert gene_archive.gene.is_unique
    census = read('revision/inputs/per_genome_reconciliation.tsv', usecols=['genome', 'n_genes'], index_col='genome')
    census['has_named_genus'] = census.index.isin(named)
    census['local_gene_rows'] = gene_archive.groupby('genome').gene.size().reindex(census.index, fill_value=0)
    coverage = census.groupby('has_named_genus').agg(genomes=('n_genes', 'size'), catalogue_genes=('n_genes', 'sum'),
                                                    local_gene_rows=('local_gene_rows', 'sum')).reset_index()
    coverage['local_gene_share'] = coverage.local_gene_rows / coverage.catalogue_genes
    coverage['genomes_with_every_gene_local'] = coverage.has_named_genus.map(
        census.n_genes.eq(census.local_gene_rows).groupby(census.has_named_genus).sum())
    write(coverage, 'local_coverage.tsv')

    frozen = read('revision/neighbour_calls_by_family.tsv.gz', index_col='og')
    # Legacy neighbour labels include families outside the reconciled target catalogue.
    source_labels = read('sorting_draft/inputs/og_annot.tsv.gz', usecols=['og', 'eggnog_og'], index_col='og').eggnog_og
    category = source_labels.loc[~source_labels.isin(['', '-', 'S'])].str[0].to_dict()
    assigned_counts = core[core.genome.isin(named)].assign(unit=lambda x: x.genome.map(named))
    all_counts = core.assign(unit=core.genome.map(legacy))
    assert all_counts.unit.notna().all()
    evidence = []
    call_rows = []
    for label, genes in [('legacy_recount', all_counts), ('assigned_genera', assigned_counts)]:
        unit_col = 'legacy_units' if label == 'legacy_recount' else 'named_units'
        counts = genes.groupby(['focal_family', 'family']).unit.nunique().rename('count').reset_index()
        # Pair support in at least three genera establishes the partner and focal minima.
        counts = counts[counts['count'].ge(3)]
        evidence.append(counts.assign(unit_definition=label))
        groups = dict(iter(counts.groupby('focal_family')))
        for family in sorted(focal):
            original, outcomes, admitted, choices = evaluate_partners(groups.get(family, counts.iloc[0:0]), int(units.at[family, unit_col]), category)
            row = tally.loc[family]
            cohort = ('sequence_dark' if row.sequence_dark else 'release_unassigned' if row.release_unassigned
                      else 'known_single_cog' if len(row.cog) == 1 and family in category else 'other')
            for i, (rule, (weight, share)) in enumerate(RULES.items()):
                observed = ''
                if family in frozen.index:
                    archived = frozen.loc[family]
                    if archived.f >= weight and archived.share >= share:
                        observed = archived.pcat
                alternatives = sorted({outcome[i] for outcome in outcomes})
                if label == 'legacy_recount':
                    assert observed in alternatives, (family, rule, observed, alternatives)
                call_rows.append(dict(family=family, cohort=cohort, unit_definition=label, rule=rule,
                                      named_genera=int(units.at[family, 'named_units']),
                                      legacy_units=int(units.at[family, 'legacy_units']),
                                      archived_call=observed, deterministic_call=original[i],
                                      possible_calls=','.join(call or 'no-call' for call in alternatives),
                                      possible_call_count=len(alternatives), call_certain=all(alternatives),
                                      call_possible=any(alternatives), eligible_partner_rows=admitted,
                                      ranked_partners_subsets=choices, truth=category.get(family, '')))
    calls = pd.DataFrame(call_rows)
    write(calls, 'focal_calls.tsv')
    write(pd.concat(evidence, ignore_index=True), 'adjacency_counts.tsv')
    named_calls = calls[calls.unit_definition.eq('assigned_genera')]
    assert named_calls[['cohort', 'rule', 'family']].duplicated().sum() == 0
    named_calls = named_calls.assign(archived_called=named_calls.archived_call.ne(''),
                                     deterministic_called=named_calls.deterministic_call.ne(''),
                                     deterministic_correct=(named_calls.deterministic_call.ne('') & named_calls.deterministic_call.eq(named_calls.truth)))
    summary = named_calls.groupby(['cohort', 'rule'], as_index=False).agg(
        focal_families=('family', 'size'), archive_calls=('archived_called', 'sum'), named_calls=('deterministic_called', 'sum'),
        named_calls_certain=('call_certain', 'sum'), named_calls_possible=('call_possible', 'sum'),
        named_single_cog_correct=('deterministic_correct', 'sum'))
    summary.loc[summary.cohort.ne('known_single_cog'), 'named_single_cog_correct'] = None
    write(summary, 'focal_summary.tsv')
    print(coverage.to_string(index=False), flush=True)
    print(summary.to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
