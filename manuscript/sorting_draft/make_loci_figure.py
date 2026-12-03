#!/usr/bin/env python3
"""Figure: conserved gene neighbourhoods of the worked families (fig_sorting_loci).

For each family, the positions two genes upstream to three genes downstream (oriented by the strand of the focal
gene) are drawn with the most frequent Pfam domain architecture at that position, the percentage of the occurrences
of the family in which it is found there, and its orientation. Positions whose most frequent architecture is present
in fewer than 12% of occurrences are left empty. Below each row, the number of occurrences in which the main
neighbours occur together (first arrangement of the family, same strand as the focal gene) is given.

Inputs (all in results/):
  LOCI_GENES     one or more per-occurrence gene tables, comma-separated (loci.py, shortlist_loci.py; 18 columns)
  OCCURRENCES    one row per occurrence with genome and phylum (loci_examples.py --families)
  FAMILIES       loci_figure_families.tsv: panel, focal_family, label, arrangements, arrangement_text
  NAMES          loci_figure_names.tsv: Pfam architecture -> label drawn above the arrow
Outputs: FIGDIR/fig_sorting_loci.pdf and .png; TABLE_DIR/loci_figure_consensus.tsv (the plotted values) and
TABLE_DIR/loci_figure_arrangements.tsv (the joint arrangements written under each row).

Command: python3 make_loci_figure.py results/loci_three_families_genes.tsv.gz,results/shortlist/shortlist_loci_genes.tsv.gz \
           results/loci_figure_occurrences.tsv.gz results/loci_figure_families.tsv results/loci_figure_names.tsv ../figures/sorting results
Usage: make_loci_figure.py LOCI_GENES[,...] OCCURRENCES FAMILIES NAMES FIGDIR TABLE_DIR"""
import sys, textwrap, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow

BLUE, ORANGE, AQUA, INK, MUTED, GRID = '#2a78d6', '#eb6834', '#1baf7a', '#0b0b0b', '#52514e', '#e4e3df'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'pdf.fonttype': 42})
EXPECTED = ['focal_family', 'genome', 'contig', 'focal_index', 'offset', 'index', 'start', 'end', 'strand', 'gene', 'family',
            'dark', 'product', 'eggnog_og', 'cog', 'ko', 'pfam', 'desc']


def main(loci_paths, occ_path, fam_path, names_path, figdir, tabdir):
    F = pd.read_csv(fam_path, sep='\t', dtype=str)
    NAME = {r.architecture: r.display.replace('\\n', '\n') for r in pd.read_csv(names_path, sep='\t', dtype=str).itertuples()}
    parts = []
    for p in loci_paths.split(','):
        x = pd.read_csv(p, sep='\t', dtype=str, keep_default_na=False, index_col=False)
        if list(x.columns) != EXPECTED: sys.exit(f'{p}: unexpected columns {list(x.columns)}')
        parts.append(x[x.focal_family.isin(F.focal_family) & ~x.focal_family.isin(set().union(*[set(q.focal_family) for q in parts]) if parts else set())])
    L = pd.concat(parts).replace('', '-'); L['offset'] = L.offset.astype(int)
    occ = pd.read_csv(occ_path, sep='\t', dtype=str, keep_default_na=False)
    phylum = occ.drop_duplicates('genome').set_index('genome').phylum
    fig, axes = plt.subplots(len(F), 1, figsize=(7.0, 1.63 * len(F)), squeeze=False); rows = []; combos = []
    for ax, (fam, lab, pl, arr, words) in zip(axes[:, 0], F[['focal_family', 'label', 'panel', 'arrangements', 'arrangement_text']].itertuples(index=False)):
        g = L[L.focal_family == fam]; f = g[g.offset == 0]; n = len(f)
        g = g.merge(f[['genome', 'contig', 'focal_index', 'strand']].rename(columns={'strand': 'fs'}), on=['genome', 'contig', 'focal_index'])
        g['o'] = g.offset * g.fs.map({'+': 1, '-': -1}); g['same'] = g.strand == g.fs
        ax.set_xlim(-2.6, 3.6); ax.set_ylim(-0.95, 1.0); ax.axis('off'); ax.plot([-2.55, 3.55], [0, 0], color=MUTED, lw=0.8, zorder=0)
        for o in range(-2, 4):
            if o == 0:
                arch, share, same, col, txt = lab, 1.0, True, ORANGE, (textwrap.fill(lab, 14) if len(lab) > 20 else lab.replace(' family', '\nfamily')) + ('\n(focal)' if ' ' in lab else '\n(focal family)')
            else:
                x = g[g.o == o]; vc = x[x.pfam != '-'].pfam.value_counts()
                if not len(vc): continue
                arch = vc.index[0]; share = vc.iloc[0] / n; same = x[x.pfam == arch].same.mean() >= 0.5; col = BLUE; txt = NAME.get(arch, arch.split(',')[0])
            rows.append(dict(family=lab, position=o, architecture=arch, occurrences=n, share=share, same_strand=bool(same)))
            if share < 0.12: continue
            d = 0.8 if same else -0.8; x0 = o - d / 2
            ax.add_patch(FancyArrow(x0, 0, d, 0, width=0.34, head_width=0.34, head_length=0.16, length_includes_head=True, facecolor=col,
                                    edgecolor='white', lw=0.8, alpha=1.0 if o == 0 else 0.25 + 0.75 * share))
            ax.text(o, 0.28, txt, ha='center', va='bottom', fontsize=6.6, color=INK, linespacing=1.0)
            if o != 0: ax.text(o, -0.27, f'{share * 100:.0f}%', ha='center', va='top', fontsize=7, color=INK)
        # joint arrangement in single occurrences
        ch = [(int(x.split(':', 1)[0]), x.split(':', 1)[1]) for x in arr.split('|')[0].split(';')]; k = 0
        for _, sub in g.groupby(['genome', 'contig', 'focal_index']):
            k += all(((sub.o == o) & (sub.pfam == p) & sub.same).any() for o, p in ch)
        combos.append(dict(family=lab, arrangement=';'.join(f'{o}:{p}' for o, p in ch), occurrences_with=k, occurrences=n))
        ax.text(3.55, -0.68, f'{words}: {k} of {n} occurrences', ha='right', va='top', fontsize=6.6, color=MUTED)
        nph = phylum.reindex(f.genome.unique()).nunique()
        ax.text(-2.6, 0.98, pl, fontsize=10, fontweight='bold', va='top')
        ax.text(-2.42, 0.96, f'{lab}: {n} occurrences in {f.genome.nunique()} species genomes, {nph} {"phylum" if nph == 1 else "phyla"}', fontsize=7.5, va='top', color=INK)
    fig.tight_layout(h_pad=0.6); fig.savefig(f'{figdir}/fig_sorting_loci.pdf'); fig.savefig(f'{figdir}/fig_sorting_loci.png', dpi=200); plt.close(fig)
    T = pd.DataFrame(rows); T.to_csv(f'{tabdir}/loci_figure_consensus.tsv', sep='\t', index=False, float_format='%.3f'); print(T.to_string(index=False))
    C = pd.DataFrame(combos); C.to_csv(f'{tabdir}/loci_figure_arrangements.tsv', sep='\t', index=False); print(C.to_string(index=False))


if __name__ == '__main__':
    if len(sys.argv) != 7: sys.exit(__doc__)
    main(*sys.argv[1:])
