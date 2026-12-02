#!/usr/bin/env python3
"""Gene neighbourhoods of selected protein families: for every occurrence, the genes within five positions on the
same contig, with family, strand, coordinates and annotation.

MASTER_DIR holds one gzipped master gene table per sample, written by m1_master.py (hypothesis-tests-20261112/
fable-pilots/explore6/), with the columns genome, contig, index, start, end, strand, gene, family, dark, Bakta locus
tag, Bakta product, eggNOG orthologous group, COG category, KEGG orthologue, Pfam architecture and eggNOG description
(first 80 characters). The output has 18 columns: focal_family ... pfam, desc (eggNOG description).
(Until 2 Dec 2026 the header lacked the final column 'desc', so that the 18 values of each row were read under 17
names; results/loci_three_families_genes.tsv.gz was repaired by adding 'desc' to its header.)

Command used (Shaheen, 23 Nov 2026, job script hypothesis-tests-20261112/round3-20261123/dark.sbatch):
  python3 loci.py MASTER_DIR loci_three_families_genes.tsv.gz \
    'V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33' 'V39PRr2__single_SemiBin_109::V39PRr2_488466_10' \
    '45PRr2__self_SemiBin_469_sub::45PRr2_43963_6'
Usage: loci.py MASTER_DIR OUT family [family ...]"""
import sys, gzip, glob, collections
MD, OUT, FAMS = sys.argv[1], sys.argv[2], set(sys.argv[3:])
with gzip.open(OUT, 'wt') as fo:
    fo.write('focal_family\tgenome\tcontig\tfocal_index\toffset\tindex\tstart\tend\tstrand\tgene\tfamily\tdark\tproduct\teggnog_og\tcog\tko\tpfam\tdesc\n')
    for fn in sorted(glob.glob(MD + '/*.tsv.gz')):
        by = collections.defaultdict(list)
        for l in gzip.open(fn, 'rt'):
            f = l.rstrip('\n').split('\t'); by[(f[0], f[1])].append(f)
        for (mag, ctg), gs in by.items():
            if not any(g[7] in FAMS for g in gs): continue
            gs.sort(key=lambda g: int(g[2]))
            for i, g in enumerate(gs):
                if g[7] in FAMS:
                    for j in range(max(0, i - 5), min(len(gs), i + 6)):
                        h = gs[j]; fo.write('\t'.join([g[7], mag, ctg, g[2], str(j - i), h[2], h[3], h[4], h[5], h[6], h[7], h[8], h[10]] + h[11:16]) + '\n')
