#!/usr/bin/env python3
"""LaTeX body (\\toprule ... \\bottomrule) of the supplementary table of individual loci, in the format of the table in
sorting_draft.tex: one block per example locus (family, example number, phylum, genus, genome, contig), one row per
gene with position, release locus tag, coordinates and strand, Pfam architecture and release product (Bakta).
Also writes the examples of the families other than the first (the new worked examples) to SHORTLIST_TSV.
Input: OUT_examples.tsv of loci_examples.py run with --families and a crosswalk (release_* columns).
Command: python3 loci_table_tex.py results/loci_figure_examples.tsv results/loci_examples_table.tex \
           results/loci_examples_shortlist.tsv
Usage: loci_table_tex.py EXAMPLES_TSV OUT_TEX SHORTLIST_TSV"""
import sys, urllib.parse, pandas as pd


def esc(s):
    s = str(s)
    for a, b in [('\\', '\\textbackslash{}'), ('_', '\\_'), ('%', '\\%'), ('&', '\\&'), ('#', '\\#'), ('$', '\\$')]: s = s.replace(a, b)
    return s


def main(inp, out, short):
    E = pd.read_csv(inp, sep='\t', dtype=str, keep_default_na=False).replace('', '-')
    fams = list(dict.fromkeys(E.family))
    E[E.family != fams[0]].to_csv(short, sep='\t', index=False)
    L = ['\\toprule', 'Pos. & Locus tag & Coordinates & Pfam & Product in the genome release \\\\', '\\midrule']
    first = True
    for (fam, ex), g in E.groupby(['family', 'example'], sort=False):
        r = g.iloc[0]; where = r.phylum + (f', {r.genus}' if r.genus not in ('-', '') else '')
        if not first: L.append('\\addlinespace')
        first = False
        L.append(f'\\multicolumn{{5}}{{l}}{{\\textit{{{esc(fam)}, example {ex}: {esc(where)}; genome {esc(r.genome)}, contig {esc(r.contig)}}}}} \\\\')
        for _, x in g.iterrows():
            pos = int(x.position); p = f'+{pos}' if pos > 0 else str(pos)
            prod = urllib.parse.unquote(x.release_product) if x.release_product != '-' else '-'
            coord = f'{int(x.start):,}--{int(x.end):,} ({x.strand})'
            L.append(f'{p} & {esc(x.release_locus_tag)} & {coord} & {esc(x.pfam.replace(",", ", "))} & {esc(prod)} \\\\')
    L.append('\\bottomrule')
    open(out, 'w').write('\n'.join(L) + '\n'); print('\n'.join(L))


if __name__ == '__main__':
    if len(sys.argv) != 4: sys.exit(__doc__)
    main(*sys.argv[1:])
