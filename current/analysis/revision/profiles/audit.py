#!/usr/bin/env python3
"""Join habitat checks to retained per-gene annotations and representative profile hits."""
import argparse
import hashlib
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
MISSING = {'', '-', 'NA'}
UNKNOWN = r'hypothetical|unknown|uncharacteri|unassigned|DUF\d+|UPF\d+|pseudogene'
GENERIC = (
    r'(?:putative |predicted |conserved )*(?:protein|domain|domains|family protein|'
    r'membrane protein|integral membrane protein|transmembrane protein|lipoprotein|'
    r'membrane-associated protein|alpha helical protein|small protein|secreted protein|'
    r'cytoplasmic protein|coiled-coil protein|cell surface protein|repeat-containing protein)'
)
MOTIF = r'\b(?:Bacillus|sporulation|spore|YetF|YdfS|YrbG|DUF421\b)'
GENE_COLUMNS = ['family', 'gene', 'genome', 'product', 'eggnog_og', 'cog', 'ko', 'pfam', 'desc']


def named(labels):
    return (~labels.isin(MISSING) & ~labels.str.contains(UNKNOWN, case=False, regex=True)
            & ~labels.str.fullmatch(GENERIC, case=False))


def annotate_genes(read, needed, catalogue):
    archive_paths = ['revision/products/evidence/master_products.tsv.gz',
                     'revision/inputs/eastern_master_genes.tsv.gz']
    sources = [read(path, usecols=GENE_COLUMNS) for path in archive_paths]
    loci = read('sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz',
                usecols=GENE_COLUMNS + ['offset', 'focal_family'])
    sources.append(loci.loc[loci.offset.eq(0) & loci.family.eq(loci.focal_family), GENE_COLUMNS])
    for genes in sources:
        assert genes.gene.is_unique
        counts = genes.groupby('family').size()
        assert counts.eq(catalogue.loc[counts.index, 'members']).all()
    genes = pd.concat(sources, keys=['master', 'eastern', 'shortlist'], names=['archive'])
    genes = genes.loc[genes.family.isin(needed)].reset_index(level='archive')
    assert genes[GENE_COLUMNS].drop_duplicates().gene.is_unique, 'Overlap disagrees between archives'
    archives = genes[['family', 'archive']].drop_duplicates().groupby('family').archive.agg(','.join)
    genes = genes.drop_duplicates('gene').drop(columns='archive')
    genes['product_named'] = named(genes['product'])
    genes['product_observed'] = ~genes['product'].isin(MISSING)
    genes['eggnog_description_named'] = named(genes['desc'])
    genes['eggnog_profile_present'] = ~genes['pfam'].isin(MISSING)
    genes['eggnog_named_pfam'] = genes['pfam'].map(
        lambda value: any(token.strip() not in MISSING and not token.strip().upper().startswith(('DUF', 'UPF'))
                          for token in value.split(',')))
    tax = read('revision/biology/evidence/taxonomy.tsv.gz').set_index('genome')
    genes = genes.join(tax, on='genome', validate='m:1')
    assert genes.canonical_gtdb_r232_classification.notna().all()
    classification = genes.canonical_gtdb_r232_classification
    genes['phylum'] = classification.str.extract(r'(?:^|;)p__([^;]*)')[0].fillna('')
    genes['genus'] = classification.str.extract(r'(?:^|;)g__([^;]*)')[0].fillna('')
    return genes, archives


def matched_results(read, convergence):
    results = []
    for variable in ['RS', 'RD', 'DS', 'km']:
        path = ('revision/transect/results/robust.tsv.gz' if variable == 'km'
                else f'revision/batch/results/robust_full_{variable}.tsv.gz')
        rows = read(path).rename(columns={'q': 'robust_q', 't': 'robust_t'})
        columns = ['family', 'screen_t', 'tree_t', 'robust_t', 'screen_q', 'tree_q', 'robust_q', 'three_tests']
        rows = rows[columns].apply(lambda s: pd.to_numeric(s, errors='coerce')
                                   if s.name not in {'family', 'three_tests'} else s)
        q = rows[['screen_q', 'tree_q', 'robust_q']]
        t = rows[['screen_t', 'tree_t', 'robust_t']]
        same_sign = t.gt(0).all(axis=1) | t.lt(0).all(axis=1)
        assert rows.three_tests.eq(q.lt(.05).all(axis=1) & same_sign).all()
        results.append(rows.rename(columns={column: f'batch_{column}' for column in columns[1:]})
                       .assign(variable=variable))
    rows = convergence.merge(pd.concat(results), on=['family', 'variable'], how='left', validate='1:1')
    rows['batch_all_three_same_direction'] = rows.batch_three_tests.eq(True) & (
        rows.batch_screen_t.gt(0).eq(rows.direction.eq('+')))
    return rows


def summarize(cohort, subset):
    return {
        'cohort': cohort,
        'families': len(subset),
        'full_member_archive': subset['observed_genes'].eq(subset['members']).sum(),
        'named_member_product': subset.member_named_genes.gt(0).sum(),
        'named_product_in_two_genomes': subset.member_named_genomes.ge(2).sum(),
        'named_product_majority_nonblank': (subset.member_named_genes * 2 > subset.member_nonblank_products).sum(),
        'named_representative_product': subset.representative_named.sum(),
        'named_legacy_mixed_description': subset.legacy_mixed_named.sum(),
        'named_members_when_mixed_description_generic_or_missing': (
            subset.member_named_genes.gt(0) & ~subset.legacy_mixed_named).sum(),
        'named_eggnog_member_description': subset.member_named_eggnog_genes.gt(0).sum(),
        'named_eggnog_member_pfam': subset.member_named_eggnog_pfam_genes.gt(0).sum(),
        'profile_hits_reported': subset.profile_rows.gt(0).sum(),
        'at_least_one_accepted_domain': subset.accepted_profile_rows.gt(0).sum(),
        'any_literature_shortlist_class_i': subset.lit_class.eq('i').sum(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--review', type=Path, default=HERE.parents[1])
    parser.add_argument('--out', type=Path, default=HERE / 'results')
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    inputs = set()

    def read(path, **kwargs):
        inputs.add(path)
        return pd.read_table(args.review / path, keep_default_na=False, **kwargs)

    def write(frame, name):
        frame.to_csv(args.out / name, sep='\t', index=False)

    convergence = read('revision/convergence.tsv')
    gate = convergence.support_block10.ge(.9) & convergence[
        ['within_batch', 'known_batch', 'pass90_three', 'refined']].eq(True).all(axis=1)
    campaign = convergence.filter(regex=r'^leave_campaign_').eq(True).all(axis=1)
    assert gate.eq(convergence.robust).all() and campaign.eq(convergence.all_campaigns).all()
    convergence['joint_gate'] = gate & campaign
    rows = matched_results(read, convergence)
    assert rows.groupby(rows.variable.eq('km')).joint_gate.sum().to_dict() == {False: 16, True: 26}
    joint_rows = rows[rows.joint_gate].copy()
    assert joint_rows.groupby(joint_rows.variable.eq('km')).family.nunique().to_dict() == {False: 13, True: 26}
    marker_unassigned = read('revision/annotations/marker_annotation_evidence.tsv').set_index('family')
    original_calls = read('revision/biology/results/all_marker_calls.tsv.gz')
    original_calls = original_calls[original_calls.analysis.eq('original')]
    assert set(marker_unassigned.index) == set(original_calls.loc[original_calls['class'].eq('match, no function'), 'family'])
    assert set(marker_unassigned.index[marker_unassigned.stable]) == set(rows.family) & set(marker_unassigned.index)
    catalogue = read('revision/annotations/reconciled_families.tsv.gz').set_index('og')
    selected = set(marker_unassigned.index) | set(rows.family)
    genes, archive = annotate_genes(read, selected, catalogue)
    family = catalogue.loc[sorted(selected), ['members', 'mapped_members', 'release_unassigned', 'release_informative',
                                              'cog', 'ko', 'pfam', 'mixed_description', 'eggnog_first_clause']].copy()
    family.index.name = 'family'
    family['consensus_unassigned'] = family.index.isin(marker_unassigned.index)
    assert family.consensus_unassigned.eq(catalogue.loc[family.index, 'methods_unassigned']).all()
    family['legacy_mixed_named'] = named(family.mixed_description)
    family['archive_sources'] = archive
    counts = genes.groupby('family')
    family['observed_genes'] = counts.size()
    assert family.observed_genes.eq(family.members).all()
    family['member_nonblank_products'] = counts.product_observed.sum()
    family['member_named_genes'] = counts.product_named.sum()
    family['member_named_eggnog_genes'] = counts.eggnog_description_named.sum()
    family['member_named_eggnog_pfam_genes'] = counts.eggnog_named_pfam.sum()
    family['member_named_genomes'] = genes[genes.product_named].groupby('family').genome.nunique().reindex(family.index, fill_value=0)
    family['representative_product'] = genes.loc[genes.gene.eq(genes.family)].set_index('family')['product'].reindex(family.index, fill_value='')
    family['representative_named'] = named(family.representative_product)
    literature = read('revision/context/shortlist_unassigned_literature.tsv').set_index('family')
    family = family.join(literature[['lit_class', 'literature', 'context_pm2']], validate='1:1')
    profiles = read('sorting_draft/results/shortlist/shortlist_reps_domains.tsv.gz').rename(columns={'query': 'family'})
    profiles['accepted_independent_evalue_le_0_001'] = profiles.domain_evalue.le(.001)
    profiles = profiles[profiles.family.isin(selected)].copy()
    grouped = profiles.groupby('family').accepted_independent_evalue_le_0_001
    family['profile_rows'] = grouped.size().reindex(family.index, fill_value=0)
    family['accepted_profile_rows'] = grouped.sum().reindex(family.index, fill_value=0)
    assert family.loc[literature.index, 'accepted_profile_rows'].gt(0).eq(literature.lit_class.ne('iii')).all()
    family['site_stable'] = family.index.isin(rows.family)
    family['joint_compartment'] = family.index.isin(joint_rows.loc[joint_rows.variable.ne('km'), 'family'])
    family['joint_transect'] = family.index.isin(joint_rows.loc[joint_rows.variable.eq('km'), 'family'])
    retained_rows = joint_rows[joint_rows.batch_all_three_same_direction]
    family['batch_retained_joint_compartment'] = family.index.isin(retained_rows.loc[retained_rows.variable.ne('km'), 'family'])
    family['batch_retained_joint_transect'] = family.index.isin(retained_rows.loc[retained_rows.variable.eq('km'), 'family'])
    for mask in ['joint_compartment', 'joint_transect']:
        assert family.loc[family[mask], 'profile_rows'].gt(0).all()

    member_labels = genes.groupby(['family', 'product', 'product_named'], as_index=False).agg(
        genes=('gene', 'size'), genomes=('genome', 'nunique'))
    member_labels = member_labels.sort_values(['family', 'genes', 'product'], ascending=[True, False, True])
    family = family.join(member_labels[member_labels.product_named].drop_duplicates('family').set_index('family')[['product', 'genes']]
                         .rename(columns={'product': 'top_named_member_product', 'genes': 'top_named_member_product_genes'}))
    joint_ids = set(joint_rows.family)
    joint_genes = genes[genes.family.isin(joint_ids)]
    by_lineage = joint_genes.groupby(['family', 'phylum'], as_index=False).agg(
        genes=('gene', 'size'), genomes=('genome', 'nunique'), named_genes=('product_named', 'sum'))
    taxon_labels = joint_genes[joint_genes['product'].str.contains(MOTIF, case=False, regex=True)]
    taxon_labels = taxon_labels.groupby(['family', 'product', 'phylum', 'genus'], as_index=False).agg(
        genes=('gene', 'size'), genomes=('genome', 'nunique'))
    cohorts = {'original_consensus_unassigned': family.consensus_unassigned,
               'original_consensus_and_release_unassigned': family.consensus_unassigned & family.release_unassigned}
    for label in ('site_stable', 'joint_compartment', 'joint_transect',
                  'batch_retained_joint_compartment', 'batch_retained_joint_transect'):
        cohorts[label] = family[label]
        cohorts[label + '_consensus_unassigned'] = family[label] & family.consensus_unassigned
        cohorts[label + '_consensus_and_release_unassigned'] = family[label] & family.consensus_unassigned & family.release_unassigned
    summary = pd.DataFrame(summarize(label, family[mask]) for label, mask in cohorts.items())
    assert summary.loc[summary.cohort.eq('original_consensus_unassigned'), 'named_member_product'].item() == 139
    assert summary.loc[summary.cohort.eq('site_stable_consensus_unassigned'), 'named_member_product'].item() == 31
    write(summary, 'cohort_coverage.tsv')
    write(family.reset_index(), 'family_evidence.tsv')
    write(joint_rows.merge(family[['consensus_unassigned', 'release_unassigned', 'lit_class', 'member_named_genes',
                                   'member_named_genomes', 'accepted_profile_rows']], on='family', validate='m:1'), 'joint_associations.tsv')
    write(profiles[profiles.family.isin(joint_ids)].sort_values(['family', 'domain_evalue']), 'joint_profile_hits.tsv')
    write(member_labels[member_labels.family.isin(joint_ids)], 'joint_product_counts.tsv')
    write(by_lineage.sort_values(['family', 'genomes'], ascending=[True, False]), 'joint_carrier_phyla.tsv')
    joint_genes.sort_values(['family', 'gene']).to_csv(
        args.out / 'joint_member_evidence.tsv.gz', sep='\t', index=False,
        compression={'method': 'gzip', 'mtime': 0})
    write(taxon_labels, 'taxon_or_spore_product_labels.tsv')
    with (args.out / 'SOURCE_SHA256SUMS').open('w') as stream:
        for path in sorted(inputs):
            with (args.review / path).open('rb') as source:
                print(f'{hashlib.file_digest(source, "sha256").hexdigest()}  {path}', file=stream)
    print(f'{len(joint_rows)} joint associations in {len(joint_ids)} distinct families. All {len(family)} audited families have complete gene coverage.')


if __name__ == '__main__':
    main()
