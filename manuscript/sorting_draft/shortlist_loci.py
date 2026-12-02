#!/usr/bin/env python3
"""Gene neighbourhoods of the shortlist families (stable three-test habitat markers).

Same extraction as loci.py (every occurrence of a focal family, with every gene within five positions on the same
contig), written as a separate script because loci.py writes a 17-field header over 18-field rows (the 'desc'
column is missing from its header). This script writes a complete 18-field header.

Input: MASTER_DIR with one gzipped gene table per sample (columns: genome, contig, index, start, end, strand, gene,
family, dark, locus_tag, product, eggnog_og, cog, ko, pfam, desc; no header), and a text file with one focal family
per line.
Output: gzipped TSV, one row per (occurrence, neighbouring gene):
focal_family genome contig focal_index offset index start end strand gene family dark product eggnog_og cog ko pfam desc
(offset = index - focal_index on the contig, not yet oriented by the focal strand).

Command used (Shaheen III, 2 Dec 2026):
  python3 shortlist_loci.py $MASTER shortlist_families.txt shortlist_loci_genes.tsv.gz
No randomness.
"""
import sys, gzip, glob, collections

MD, FAMFILE, OUT = sys.argv[1:4]
FAMS = set(l.strip() for l in open(FAMFILE) if l.strip())
HEAD = ['focal_family', 'genome', 'contig', 'focal_index', 'offset', 'index', 'start', 'end', 'strand', 'gene',
        'family', 'dark', 'product', 'eggnog_og', 'cog', 'ko', 'pfam', 'desc']
with gzip.open(OUT, 'wt') as fo:
    fo.write('\t'.join(HEAD) + '\n')
    for fn in sorted(glob.glob(MD + '/*.tsv.gz')):
        by = collections.defaultdict(list)
        for l in gzip.open(fn, 'rt'):
            f = l.rstrip('\n').split('\t')
            by[(f[0], f[1])].append(f)
        for (mag, ctg), gs in by.items():
            if not any(g[7] in FAMS for g in gs):
                continue
            gs.sort(key=lambda g: int(g[2]))
            for i, g in enumerate(gs):
                if g[7] not in FAMS:
                    continue
                for j in range(max(0, i - 5), min(len(gs), i + 6)):
                    h = gs[j]
                    row = [g[7], mag, ctg, g[2], str(j - i), h[2], h[3], h[4], h[5], h[6], h[7], h[8], h[10]] + h[11:16]
                    assert len(row) == len(HEAD)
                    fo.write('\t'.join(row) + '\n')
