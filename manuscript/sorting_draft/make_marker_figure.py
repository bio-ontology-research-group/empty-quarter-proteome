#!/usr/bin/env python3
"""Figure 3 of sorting_draft.tex (fig_sorting_markers): habitat markers under the screen, the tree test, both tests
and all three tests, and their support.

Every plotted number is read from tables in RESULTS (nothing is typed in):
  habitat_tests_by_family.tsv.gz    screen and tree q values and t statistics (panel a, screen and tree bars)
  habitat_marker_candidates.tsv.gz  the 1,307 two-test markers, one row per family and variable, with the robust
                                    permutation test (rp_t, rp_q), site support and COG category (panels a, b, d)
  marker_intersections.tsv          cross-check of the screen, tree and two-test counts
  site_resample_intervals.tsv       2.5th-97.5th percentiles over 100 draws of sites (marker_summaries.py; panel a)
  lineage_replication.tsv           replication of direction across halves of the taxonomic families (panel c)
Definitions: screen q < 0.05; tree q < 0.05; two tests = both, same sign; three tests = two tests and robust
permutation test q < 0.05 with the sign of the screen, for the same habitat variable. Site support of a family =
largest share of site draws in which it was supported by both tests for a variable for which it passes the rule.
Outputs: OUTDIR/fig_sorting_markers.pdf and .png; RESULTS/marker_figure_counts.tsv (every count shown).

Command: python3 make_marker_figure.py results ../figures/sorting
Usage: make_marker_figure.py RESULTS OUTDIR"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

BLUE, ORANGE, AQUA, RUST, INK, MUTED, GRID = '#2a78d6', '#eb6834', '#1baf7a', '#8f2f0c', '#0b0b0b', '#52514e', '#e4e3df'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK,
                     'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.linewidth': 0.6, 'pdf.fonttype': 42})
KS = ['RS', 'RD', 'DS', 'km']; CN = ['Root-adjacent vs\nsurface', 'Root-adjacent vs\nshallow subsurface', 'Shallow subsurface\nvs surface', 'Transect\nposition']
LONG = dict(RS='root-adjacent vs surface', RD='root-adjacent vs subsurface', DS='subsurface vs surface', km='transect position')
COG = {'V': 'Defence', 'T': 'Signal transduction', 'P': 'Inorganic ion transport', 'K': 'Transcription', 'Q': 'Secondary metabolites', 'I': 'Lipid metabolism',
       'M': 'Cell envelope', 'C': 'Energy production', 'E': 'Amino acid metabolism', 'G': 'Carbohydrate metabolism', 'H': 'Coenzyme metabolism', 'J': 'Translation', 'N': 'Cell motility', 'L': 'Replication and repair', 'O': 'Protein turnover',
       'U': 'Intracellular trafficking', 'F': 'Nucleotide metabolism', 'D': 'Cell cycle', 'A': 'RNA processing',
       'B': 'Chromatin structure', 'W': 'Extracellular structures', 'Y': 'Nuclear structure', 'Z': 'Cytoskeleton'}


def lab(ax, s, x=-0.16): ax.text(x, 1.05, s, transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom', color=INK)
def grid(ax, axis='y'): ax.grid(axis=axis, color=GRID, lw=0.6); ax.set_axisbelow(True)


def main(R, O):
    M = pd.read_csv(f'{R}/habitat_tests_by_family.tsv.gz', sep='\t', low_memory=False).set_index('family')
    C = pd.read_csv(f'{R}/habitat_marker_candidates.tsv.gz', sep='\t')
    X = pd.read_csv(f'{R}/marker_intersections.tsv', sep='\t')
    I = pd.read_csv(f'{R}/site_resample_intervals.tsv', sep='\t'); I = I[I.resampling == 'sites'].set_index(['variable', 'rule'])
    LR = pd.read_csv(f'{R}/lineage_replication.tsv', sep='\t').set_index('variable').reindex(KS)
    counts = []
    def note(panel, what, variable, value): counts.append(dict(panel=panel, quantity=what, variable=variable, value=value))

    scr = {k: M['q_' + k] < .05 for k in KS}; tre = {k: M[f'q_{k}_tree'] < .05 for k in KS}
    both = {k: scr[k] & tre[k] & (np.sign(M['t_' + k]) == np.sign(M[f't_{k}_tree'])) for k in KS}
    C['three'] = (C.rp_q < .05) & (np.sign(C.rp_t) == np.sign(C.screen_t))
    two_n = C.groupby('variable').size().reindex(KS); three_n = C[C.three].groupby('variable').size().reindex(KS)
    # consistency of the candidate table with the family table and with marker_intersections.tsv
    for k in KS:
        assert two_n[k] == both[k].sum(), (k, two_n[k], both[k].sum())
        row = X[(X.model == 'tree') & (X.variable == LONG[k])].iloc[0]
        assert (row.main, row.alt, row.retained) == (scr[k].sum(), tre[k].sum(), both[k].sum()), (k, row)
    fam3 = C[C.three].groupby('family').agg(support=('site_support', 'max'), cls=('class', 'first'))
    fam2 = C.groupby('family').agg(support=('site_support', 'max'), cls=('class', 'first'))

    fig = plt.figure(figsize=(7.0, 9.0)); gs = fig.add_gridspec(3, 2, height_ratios=[1, 0.9, 1.7])
    ax = [fig.add_subplot(gs[0, :]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1]), fig.add_subplot(gs[2, :])]
    # a: families per rule and variable
    a = ax[0]; w = 0.2
    uni = {'screen': int(pd.concat(scr, axis=1).any(axis=1).sum()), 'tree': int(pd.concat(tre, axis=1).any(axis=1).sum()),
           'two tests': C.family.nunique(), 'three tests': len(fam3)}
    series = [('Screen within taxonomic families', np.array([scr[k].sum() for k in KS]), BLUE, 'screen', uni['screen']),
              ('Test on the phylogenetic tree', np.array([tre[k].sum() for k in KS]), AQUA, 'tree', uni['tree']),
              ('Two tests, same direction', two_n.to_numpy(), ORANGE, 'both', uni['two tests']),
              ('Three tests, same direction', three_n.to_numpy(), RUST, None, uni['three tests'])]
    for i, (nm, v, c, key, u) in enumerate(series):
        x = np.arange(4) + (i - 1.5) * (w + 0.02); a.bar(x, v, w, color=c, label=f'{nm} ({u:,} families)')
        hi = v.copy()
        if key:
            lo = np.array([I.at[(k, key), 'lo_2_5'] for k in KS]); hi = np.array([I.at[(k, key), 'hi_97_5'] for k in KS]); a.vlines(x, lo, hi, color=INK, lw=0.9)
            for k, l, h in zip(KS, lo, hi): note('a', f'{key} 2.5-97.5 percentile over site draws', k, f'{l}-{h}')
        for xx, vv, hh, k in zip(x, v, hi, KS):
            a.text(xx, max(vv, hh) + 110, f'{int(vv):,}', ha='center', fontsize=5.8); note('a', nm, k, int(vv))
    a.set_xticks(range(4)); a.set_xticklabels(CN, fontsize=7); a.set_ylabel('Protein families (5% FDR)'); a.set_ylim(0, 7600)
    a.legend(frameon=False, fontsize=6.6, loc='upper right', title='Families for at least one variable in parentheses', title_fontsize=6.3); grid(a); lab(a, 'a', -0.07)
    for k, v in uni.items(): note('a', f'{k}, unique families', 'any', v)
    # b: site support of the three-test families
    a = ax[1]; s = (fam3.support * 100).round().astype(int); un = fam3.cls != 'known function'; bins = list(range(0, 100, 10)) + [101]
    h_as = np.histogram(s[~un], bins)[0]; h_un = np.histogram(s[un], bins)[0]; x = np.arange(10) * 10 + 5
    a.bar(x, h_as, 9.4, color=ORANGE, label='Assigned function'); a.bar(x, h_un, 9.4, bottom=h_as, color=INK, label='Function-unassigned')
    st = s >= 90; n90, n90u = int(st.sum()), int((st & un).sum()); n50, n50u = int((s >= 50).sum()), int(((s >= 50) & un).sum())
    a.annotate(f'{n90} families\n({n90u} unassigned)\nin ≥90% of draws', xy=(95, h_as[-1] + h_un[-1]), xytext=(99, (h_as + h_un).max() * 1.12),
               fontsize=6.3, ha='right', va='bottom', color=INK, arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.6))
    a.set_xlim(0, 100); a.set_ylim(0, (h_as + h_un).max() * 1.75)
    a.set_xticks(range(0, 101, 20)); a.set_xticklabels([f'{v / 100:.1f}' for v in range(0, 101, 20)])
    a.set_xlabel('Share of site draws in which\nthe family is supported by both tests'); a.set_ylabel(f'Three-test families (n = {len(fam3)})')
    a.legend(frameon=False, fontsize=6.3, loc='upper left'); grid(a); lab(a, 'b')
    note('b', 'three-test families', 'any', len(fam3)); note('b', 'of them function-unassigned (none sequence-dark)', 'any', int(un.sum()))
    note('b', 'three-test families with site support >= 90%', 'any', n90); note('b', '... function-unassigned', 'any', n90u)
    note('b', 'three-test families with site support >= 50%', 'any', n50); note('b', '... function-unassigned', 'any', n50u)
    for lo_, hi_, va, vu in zip(bins[:-1], bins[1:], h_as, h_un): note('b', f'histogram bin {lo_}-{min(hi_, 100)}% (assigned, unassigned)', 'any', f'{va}, {vu}')
    s2 = (fam2.support * 100).round(); note('b', 'two-test families with site support >= 90% (old panel)', 'any', int((s2 >= 90).sum()))
    note('b', 'two-test families with site support >= 50% (old panel)', 'any', int((s2 >= 50).sum()))
    # c: replication across lineages (screen)
    a = ax[2]; rep = (LR.same_sign * 100).round().astype(int).to_numpy(); nrep = LR.strong_median.to_numpy()
    a.bar(range(4), rep, 0.6, color=BLUE); a.axhline(50, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    for i in range(4):
        a.text(i, rep[i] + 1.5, f'{rep[i]}%\n(n={nrep[i]})', ha='center', fontsize=6.3); note('c', 'same direction in other half (%), n strong', KS[i], f'{rep[i]}, {nrep[i]}')
    a.set_xticks(range(4)); a.set_xticklabels(['Root-\nadjacent\nvs surface', 'Root-\nadjacent vs\nshallow\nsubsurface', 'Shallow\nsubsurface vs\nsurface', 'Transect\nposition'], fontsize=6.3); a.set_ylim(0, 105); a.set_ylabel('Same direction in the other\nhalf of the lineages (%)'); grid(a); lab(a, 'c')
    # d: annotated three-test markers of the root contrasts by COG category and direction
    a = ax[3]; T = C[C.three & (C['class'] == 'known function') & (C.cog.astype(str).str.len() == 1) & C.variable.isin(['RS', 'RD'])]
    rows = []
    for c, g in T.groupby('cog'):
        if c == 'S' or g.family.nunique() < 5: continue
        if c not in COG: raise ValueError(f'Unlabelled COG category {c}')
        root = g[g.direction == '+'].family.nunique(); away = g[g.direction == '-'].family.nunique(); rows.append((COG[c], root, away))
        note('d', 'three-test root contrast markers: more frequent near roots, away from roots', COG[c], f'{root}, {away}')
    rows.sort(key=lambda r: (r[1] - r[2]) / max(1, r[1] + r[2])); y = np.arange(len(rows)); mx = max(max(r[1], r[2]) for r in rows)
    a.barh(y, [r[1] for r in rows], 0.7, color=AQUA); a.barh(y, [-r[2] for r in rows], 0.7, color=ORANGE); a.set_xlim(-mx * 1.3, mx * 1.3)
    for yy, r in zip(y, rows): a.text(r[1] + mx * 0.02, yy, str(r[1]), va='center', fontsize=6.5); a.text(-r[2] - mx * 0.02, yy, str(r[2]), va='center', ha='right', fontsize=6.5)
    a.text(-mx * 1.27, len(rows) - 0.2, 'more frequent in species\naway from roots', fontsize=7, color=INK, va='top'); a.text(mx * 1.27, 2.2, 'more frequent in\nroot-adjacent species', fontsize=7, color=INK, ha='right', va='top')
    a.axvline(0, color=MUTED, lw=0.6); a.set_yticks(y); a.set_yticklabels([r[0] for r in rows], fontsize=7)
    a.set_xlabel('Three-test markers of root-adjacent against surface or shallow subsurface soil (families)')
    step = 5 if mx <= 30 else 10; t = np.arange(0, mx + 1, step); tt = np.concatenate([-t[:0:-1], t]); a.set_xticks(tt); a.set_xticklabels([str(abs(int(v))) for v in tt]); grid(a, 'x'); lab(a, 'd', -0.3)
    fig.tight_layout(w_pad=1.5, h_pad=1.3); fig.savefig(f'{O}/fig_sorting_markers.pdf'); fig.savefig(f'{O}/fig_sorting_markers.png', dpi=200); plt.close(fig)
    out = pd.DataFrame(counts); out.to_csv(f'{R}/marker_figure_counts.tsv', sep='\t', index=False); print(out.to_string(index=False))


if __name__ == '__main__':
    if len(sys.argv) != 3: sys.exit(__doc__)
    main(*sys.argv[1:])
