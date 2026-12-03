#!/usr/bin/env python3
"""Lineages and functions of the habitat markers (main-text table on the biology of the markers).

Habitat markers = two-test candidates that the robust permutation test supports with the same sign (871 families).
For every marker and habitat variable the carrier species are assigned to GTDB lineages; a lineage is the main carrier
of a marker when it holds more carrier species than any other lineage of that rank. Output:
  marker_taxa_<rank>.tsv   per lineage: species genomes in the catalogue, markers carried (>= 5 carrier species),
                           markers for which it is the main carrier, the latter by habitat (variable and direction)
  marker_functions.tsv     per habitat (variable and direction): markers per COG category
  marker_products.tsv      per habitat: most frequent product descriptions and Pfam architectures of the markers
Usage: marker_biology.py CANDIDATES OG_BY_SPECIES TAXONOMY OUTDIR
Command used: python3 marker_biology.py results/habitat_marker_candidates.tsv.gz inputs/og_by_species.tsv.gz \
  inputs/taxonomy_r232.tsv results/marker_biology
"""
import sys, gzip, collections, os
import numpy as np, pandas as pd
cand, ogf, taxf, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
d = pd.read_csv(cand, sep='\t')
d = d[(d.rp_q < 0.05) & (np.sign(d.rp_t) == np.sign(d.screen_t))].copy()
d['habitat'] = d.variable + d.direction
fams = set(d.family)
tax = pd.read_csv(taxf, sep='\t').set_index('genome')['canonical_gtdb_r232_classification']
ranks = {'phylum': 1, 'class': 2, 'order': 3, 'family': 4, 'genus': 5}
def lin(g, r):
    t = tax.get(g)
    if not isinstance(t, str): return None
    p = t.split(';')
    return ';'.join(p[1:r + 1]) if len(p) > r and len(p[r]) > 3 else None
carriers = {}
with gzip.open(ogf, 'rt') as f:
    for line in f:
        k = line.split('\t', 1)[0]
        if k in fams:
            carriers[k] = line.rstrip('\n').split('\t')[2].split(',')
assert len(carriers) == len(fams), (len(carriers), len(fams))
habs = sorted(d.habitat.unique())
for rname, r in ranks.items():
    nsp = collections.Counter(filter(None, (lin(g, r) for g in tax.index)))
    carried = collections.Counter(); main = collections.Counter(); byhab = collections.defaultdict(collections.Counter)
    for fam, sp in carriers.items():
        c = collections.Counter(filter(None, (lin(g, r) for g in sp)))
        if not c: continue
        for t, n in c.items():
            if n >= 5: carried[t] += 1
        top = c.most_common(1)[0][0]
        main[top] += 1
        for h in d.loc[d.family == fam, 'habitat']: byhab[top][h] += 1
    rows = [dict(lineage=t, species_genomes=nsp[t], markers_carried=carried[t], markers_main_carrier=main[t],
                 **{h: byhab[t][h] for h in habs}) for t in set(carried) | set(main)]
    pd.DataFrame(rows).sort_values(['markers_main_carrier', 'markers_carried'], ascending=False).to_csv(
        f'{out}/marker_taxa_{rname}.tsv', sep='\t', index=False)
rows = []
for h, x in d.groupby('habitat'):
    c = collections.Counter()
    for v in x.cog.fillna('-'):
        for ch in (v if v != '-' else '-'): c[ch] += 1
    for k, n in c.most_common(): rows.append(dict(habitat=h, markers=len(x), cog=k, n=n))
pd.DataFrame(rows).to_csv(f'{out}/marker_functions.tsv', sep='\t', index=False)
rows = []
for h, x in d.groupby('habitat'):
    for col in ['desc', 'pfam']:
        for k, n in x[col].fillna('-').value_counts().head(40).items():
            rows.append(dict(habitat=h, kind=col, term=k, n=n))
pd.DataFrame(rows).to_csv(f'{out}/marker_products.tsv', sep='\t', index=False)
print('markers', len(fams), 'rows', len(d))
