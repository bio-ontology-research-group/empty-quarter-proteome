#!/usr/bin/env python3
"""Figure 1 of sorting_draft.tex (fig_sorting_overview): the survey and the protein families.

a, the 59 transect sites with shotgun samples in the core set, by latitude and longitude (no base map), sized by the
   number of samples and coloured by the number of visits; the line joins successive sites along the transect.
b, the three soil compartments: shotgun samples of the core set, sites and site visits of each.
c, classes of protein family among all families, families in >= 5 species and families in >= 20 species.
Inputs (results/overview/, written by overview_tables.py): sites.tsv, compartments.tsv, family_classes.tsv.
Outputs: OUTDIR/fig_sorting_overview.pdf and .png.
Command: python3 make_overview_figure.py results/overview ../figures/sorting
Usage: make_overview_figure.py OVERVIEW_DIR OUTDIR"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

BLUE, ORANGE, AQUA, INK, MUTED, GRID, LIGHT = '#2a78d6', '#eb6834', '#1baf7a', '#0b0b0b', '#52514e', '#e4e3df', '#c9c8c3'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK,
                     'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.linewidth': 0.6, 'pdf.fonttype': 42})
COMPS = [('surface', 'Surface soil', '0 cm'), ('subsurface', 'Shallow subsurface soil', '5-10 cm'), ('root-adjacent', 'Root-adjacent soil', '5-10 cm, at plant roots')]


def lab(ax, s, x=-0.1): ax.text(x, 1.04, s, transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom', color=INK)


def main(D, O):
    S = pd.read_csv(f'{D}/sites.tsv', sep='\t').sort_values('transect_km'); C = pd.read_csv(f'{D}/compartments.tsv', sep='\t').set_index('compartment')
    F = pd.read_csv(f'{D}/family_classes.tsv', sep='\t').set_index('family_set')
    fig = plt.figure(figsize=(7.0, 6.2)); gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], width_ratios=[1, 1.25])
    # a: sites
    a = fig.add_subplot(gs[0, :]); S['n'] = S[[f'samples_{c}' for c, _, _ in COMPS]].sum(axis=1)
    a.plot(S.longitude, S.latitude, color=LIGHT, lw=1.0, zorder=1)
    cmap = matplotlib.colormaps['Blues']; norm = matplotlib.colors.Normalize(0, S.visits.max())
    sc = a.scatter(S.longitude, S.latitude, s=8 + 2.2 * S.n, c=S.visits, cmap=cmap, norm=norm, edgecolor=INK, lw=0.4, zorder=2)
    for _, r in S.iloc[[0, -1]].iterrows():
        a.annotate(f'site {int(r.site)}', (r.longitude, r.latitude), xytext=(0, -14), textcoords='offset points', ha='center', fontsize=6.5, color=MUTED)
    a.set_aspect(1 / np.cos(np.radians(S.latitude.mean()))); a.set_xlabel('Longitude (°E)'); a.set_ylabel('Latitude (°N)')
    a.set_xlim(S.longitude.min() - 0.5, S.longitude.max() + 0.5); a.set_ylim(S.latitude.min() - 0.9, S.latitude.max() + 0.9)
    a.text(0.01, 0.97, f'{len(S)} sites, {S.path_km.max():,.0f} km along the transect\n(summed great-circle distance between successive sites)',
           transform=a.transAxes, va='top', fontsize=7, color=INK)
    cb = fig.colorbar(sc, ax=a, shrink=0.6, pad=0.01, ticks=range(1, int(S.visits.max()) + 1)); cb.set_label('Visits with shotgun samples', fontsize=7); cb.ax.tick_params(labelsize=6.5)
    for n in (3, 10, 20):
        a.scatter([], [], s=8 + 2.2 * n, facecolor='white', edgecolor=INK, lw=0.4, label=f'{n} samples')
    a.legend(frameon=False, fontsize=6.5, loc='lower right', scatterpoints=1, borderpad=0.2, labelspacing=0.9)
    lab(a, 'a', -0.07)
    # b: compartments
    b = fig.add_subplot(gs[1, 0]); y = np.arange(3)[::-1]; v = [C.at[c, 'samples'] for c, _, _ in COMPS]
    b.barh(y, v, 0.6, color='#8a8984')
    for yy, (c, nm, dep), vv in zip(y, COMPS, v):
        b.text(vv + 4, yy, f'{vv} samples\n{C.at[c, "sites"]} sites, {C.at[c, "site_visits"]} visits', va='center', fontsize=6.5, color=INK)
    b.set_yticks(y); b.set_yticklabels([f'{nm}\n({dep})' for _, nm, dep in COMPS], fontsize=7); b.set_xlim(0, max(v) * 1.75)
    b.set_xlabel(f'Shotgun samples (transect sites, n = {C.at["all", "samples"]})'); b.grid(axis='x', color=GRID, lw=0.6); b.set_axisbelow(True); lab(b, 'b', -0.55)
    # c: family classes, share of families per set
    c = fig.add_subplot(gs[1, 1])
    classes = [('assigned function', 'Assigned function', BLUE), ('function-unassigned', 'Function-unassigned', ORANGE), ('sequence-dark', 'Sequence-dark', AQUA),
               ('not classified', 'Not classified (one genus)', LIGHT), ('database match, class not computed', 'Database match, class not computed', GRID)]
    sets = [('all families', 'All families'), ('present in >= 5 species', 'In ≥5 species'), ('present in >= 20 species', 'In ≥20 species')]
    y = np.arange(3)[::-1]
    for yy, (key, nm) in zip(y, sets):
        tot = F.at[key, 'families']; left = 0
        for k, _, col in classes:
            val = F.at[key, k]
            if pd.isna(val) or val == 0: continue
            w = val / tot * 100; c.barh(yy, w, 0.6, left=left, color=col, edgecolor='white', lw=0.8)
            if k in ('function-unassigned', 'sequence-dark') or w > 12:
                txt = f'{int(val):,}'; tx = left + w / 2 if w > 12 else left + w + 0.8
                c.text(tx, yy + (0 if w > 12 else 0.42), txt, ha='center' if w > 12 else 'left', va='center', fontsize=5.8, color=INK if col != BLUE else 'white')
            left += w
    c.set_yticks(y); c.set_yticklabels([f'{nm}\n{F.at[k, "families"]:,}' for k, nm in sets], fontsize=7); c.set_xlim(0, 100); c.set_xlabel('Share of families (%)')
    hs = [plt.Rectangle((0, 0), 1, 1, color=col) for _, _, col in classes]
    c.legend(hs, [nm for _, nm, _ in classes], frameon=False, fontsize=6.2, loc='upper center', bbox_to_anchor=(0.32, -0.28), ncol=2)
    lab(c, 'c', -0.3)
    fig.tight_layout(w_pad=1.0, h_pad=1.2); fig.savefig(f'{O}/fig_sorting_overview.pdf'); fig.savefig(f'{O}/fig_sorting_overview.png', dpi=200); plt.close(fig)


if __name__ == '__main__':
    if len(sys.argv) != 3: sys.exit(__doc__)
    main(*sys.argv[1:])
