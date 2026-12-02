#!/usr/bin/env python3
"""Real gene loci beside the consensus neighbourhoods of the worked families.

Input: one or more per-occurrence gene tables (loci.py or shortlist_loci.py: every occurrence of a family with the
genes within five positions on the same contig; 18 columns, focal_family ... pfam, desc) and the GTDB R232
classification. For every occurrence, the neighbourhood is oriented by the strand of the focal gene and compared with
the consensus (most frequent Pfam architecture at each of the positions -2..+3 that is present in at least 12% of
occurrences, with its strand). Output:
 - OUT_occurrences.tsv.gz: one row per occurrence with genome, phylum, contig, focal gene, coordinates and the number
   of consensus positions matched (and whether all are matched);
 - OUT_examples.tsv: for each family, the best-matching occurrence in the phylum with most occurrences and in the
   next phylum, with every gene from -3 to +4: identifiers, coordinates, strand, family, Pfam, KEGG, product;
 - OUT_combinations.tsv: number of occurrences in which given neighbours occur together (same strand as the focal
   gene).
Families: by default the three families of the first version of the loci figure (DUF4212, DUF485, DUF2271);
with --families, a table with the columns focal_family, label and arrangements (arrangements separated by '|', each
a ';'-separated list of position:Pfam architecture), e.g. results/loci_figure_families.tsv.
Optional CROSSWALK: rows of the gene-level crosswalk of the data paper for the example contigs (columns 1 gene,
9 match, 10 locus tag, 11 product of the public genome release, Bakta); added to every example gene.

Commands:
  python3 loci_examples.py results/loci_three_families_genes.tsv.gz INPUT/taxonomy_r232.tsv results/loci CROSSWALK_ROWS
  python3 loci_examples.py results/loci_three_families_genes.tsv.gz,results/shortlist/shortlist_loci_genes.tsv.gz \
      INPUT/taxonomy_r232.tsv results/loci_figure results/loci_figure_crosswalk_rows.tsv.gz --families results/loci_figure_families.tsv
Usage: loci_examples.py LOCI_TSV_GZ[,LOCI_TSV_GZ...] TAXONOMY OUT_PREFIX [CROSSWALK] [--families TSV]"""
import sys, argparse, pandas as pd

DEFAULT = pd.DataFrame([
    ('V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33', 'DUF4212', '1:SSF|1:SSF;2:ACAS_N,AMP-binding,AMP-binding_C'),
    ('V39PRr2__single_SemiBin_109::V39PRr2_488466_10', 'DUF485', '-1:LytTR,Response_reg;1:SSF|-2:HATPase_c,His_kinase;-1:LytTR,Response_reg;1:SSF'),
    ('45PRr2__self_SemiBin_469_sub::45PRr2_43963_6', 'DUF2271', '-1:PepSY_TM_like_2;1:DUF4198;2:ApbE')], columns=['focal_family', 'label', 'arrangements'])
COLS = ['focal', 'genome', 'contig', 'focal_index', 'offset', 'index', 'start', 'end', 'strand', 'gene', 'family', 'dark', 'product', 'eggnog_og', 'cog', 'ko', 'pfam', 'desc']


def parse_arr(s):
    return [[(int(x.split(':', 1)[0]), x.split(':', 1)[1]) for x in a.split(';')] for a in s.split('|') if a]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('loci'); ap.add_argument('taxonomy'); ap.add_argument('out'); ap.add_argument('crosswalk', nargs='?')
    ap.add_argument('--families'); a = ap.parse_args()
    FAM = pd.read_csv(a.families, sep='\t', dtype=str) if a.families else DEFAULT
    NAMES = dict(zip(FAM.focal_family, FAM.label)); OUT = a.out
    parts = []
    for p in a.loci.split(','):
        x = pd.read_csv(p, sep='\t', header=0, names=COLS, dtype=str, index_col=False).fillna('-').replace('', '-')
        parts.append(x[x.focal.isin(NAMES) & ~x.focal.isin(pd.concat(parts).focal.unique() if parts else [])])
    L = pd.concat(parts)
    for c in ('offset', 'start', 'end', 'focal_index'): L[c] = L[c].astype(int)
    T = pd.read_csv(a.taxonomy, sep='\t').set_index('genome').iloc[:, -1].str.split(';', expand=True); phy = T[1].str[3:]; gen = T[5].str[3:]
    occ_rows = []; ex_rows = []; key = ['genome', 'contig', 'focal_index']
    for focal, lab in NAMES.items():
        g = L[L.focal == focal].copy(); f = g[g.offset == 0][['genome', 'contig', 'focal_index', 'strand']].rename(columns={'strand': 'fs'})
        g = g.merge(f, on=key); sgn = g.fs.map({'+': 1, '-': -1}); g['o'] = g.offset * sgn; g['same'] = g.strand == g.fs
        n = len(f); cons = {}
        for o in [-2, -1, 1, 2, 3]:
            x = g[(g.o == o) & (g.pfam != '-')]; vc = x.pfam.value_counts()
            if len(vc) and vc.iloc[0] / n >= 0.12: arch = vc.index[0]; cons[o] = (arch, x[x.pfam == arch].same.mean() >= 0.5)
        def score(d):
            s = 0
            for o, (arch, st) in cons.items():
                r = d[d.o == o]; s += int(len(r) > 0 and r.pfam.iloc[0] == arch and bool(r.same.iloc[0]) == st)
            return s
        sc = g.groupby(key)[['o', 'pfam', 'same']].apply(score).rename('matched').reset_index()
        sc = sc.merge(f, on=key); sc['family'] = lab; sc['phylum'] = sc.genome.map(phy); sc['genus'] = sc.genome.map(gen); sc['consensus_positions'] = len(cons)
        foc = g[g.offset == 0].set_index(key)[['gene', 'start', 'end']]; sc = sc.join(foc, on=key)
        occ_rows.append(sc)
        print(f'{lab}: occurrences {n}, genomes {sc.genome.nunique()}, consensus positions {len(cons)} {cons}; all positions matched in {(sc.matched == len(cons)).sum()} '
              f'({(sc.matched == len(cons)).mean():.0%}), at least all but one in {(sc.matched >= len(cons) - 1).mean():.0%}; phyla {sc.phylum.value_counts().head(4).to_dict()}')
        picks = [sc[sc.phylum == p].sort_values(['matched', 'genome'], ascending=[False, True]).iloc[0] for p in sc.phylum.value_counts().index[:2]]
        for i, c in enumerate(picks):
            d = g[(g.genome == c.genome) & (g.contig == c.contig) & (g.focal_index == c.focal_index) & (g.o.between(-3, 4))].sort_values('o')
            for _, r in d.iterrows():
                ex_rows.append(dict(family=lab, example=i + 1, phylum=c.phylum, genus=c.genus, genome=r.genome, contig=r.contig, position=r.o, gene=r.gene, start=r.start, end=r.end,
                                    strand=r.strand, orientation='same' if r.same else 'opposite', protein_family=r.family, pfam=r.pfam, ko=r.ko, cog=r.cog, product=r['product'],
                                    consensus=cons.get(r.o, ('-',))[0] if r.o != 0 else lab, matched_positions=f'{c.matched} of {len(cons)}'))
    O = pd.concat(occ_rows); O.to_csv(OUT + '_occurrences.tsv.gz', sep='\t', index=False)
    E = pd.DataFrame(ex_rows)
    if a.crosswalk:
        X = pd.read_csv(a.crosswalk, sep='\t', header=None, dtype=str).iloc[:, [0, 8, 9, 10]]; X.columns = ['gene', 'release_match', 'release_locus_tag', 'release_product']
        E = E.merge(X.drop_duplicates('gene'), on='gene', how='left')
    E.to_csv(OUT + '_examples.tsv', sep='\t', index=False)
    print(E[['family', 'example', 'phylum', 'genome', 'contig', 'position', 'gene', 'start', 'end', 'strand', 'pfam', 'ko']].to_string(index=False))
    # arrangements present together in single occurrences (same strand as the focal gene)
    G = L.merge(L[L.offset == 0][['focal', 'genome', 'contig', 'focal_index', 'strand']].rename(columns={'strand': 'fs'}), on=['focal', 'genome', 'contig', 'focal_index'])
    G['o'] = G.offset * G.fs.map({'+': 1, '-': -1}); G['same'] = G.strand == G.fs
    with open(OUT + '_combinations.tsv', 'w') as fo:
        fo.write('family\tarrangement\toccurrences_with\toccurrences\n')
        for focal, arrs in zip(FAM.focal_family, FAM.arrangements):
            for ch in parse_arr(arrs):
                s = G[G.focal == focal]; n = 0; tot = 0
                for _, sub in s.groupby(['genome', 'contig', 'focal_index']):
                    tot += 1; n += all(((sub.o == o) & (sub.pfam == p) & sub.same).any() for o, p in ch)
                fo.write(f'{NAMES[focal]}\t{";".join(f"{o}:{p}" for o, p in ch)}\t{n}\t{tot}\n')


if __name__ == '__main__':
    main()
