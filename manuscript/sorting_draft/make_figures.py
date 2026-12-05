#!/usr/bin/env python3
"""Two figures of sorting_draft.tex: fig_sorting_species (Fig. "species sort between soil compartments") and
fig_sorting_unknown (Fig. "evidence for families without assigned function"). The other figures are drawn by
make_overview_figure.py, make_marker_figure.py, make_loci_figure.py and make_repertoire_figure.py.

Inputs
  INPUT/q4_species_pref.tsv      compartment preference of each species genome, all sites and two random site halves
                                 (q4_pref.py; one of the six inputs of the habitat tests)
  INPUT/bc_by_pairtype.json      Bray-Curtis dissimilarity of sample pairs by pair type (q4_pref.py)
  INPUT/hydro_by_genome.tsv      hydrophilic, glycine-rich proteins per genome, Rub' al-Khali and SPIRE genomes
                                 (hydrophilic_by_genome.py)
  RESULTS/neighbour_calls_by_family.tsv.gz  functional category called from gene neighbours (panels a, b)
Panel c of fig_sorting_unknown (share of hydrophilic, glycine-rich proteins by annotation class: 0.21, 1.36, 3.38%)
uses composition_by_class.tsv, rebuilt from the family composition and annotation inputs.
Neighbour rules: permissive f >= 1 and share >= 0.7; strict f >= 2 and share >= 0.9 (as in the Methods).
Command: python3 make_figures.py INPUT results ../figures/sorting
Usage: make_figures.py INPUT RESULTS OUTDIR"""
from pathlib import Path
import sys, json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
if len(sys.argv) != 4: sys.exit(__doc__)
D, RES, O = sys.argv[1], sys.argv[2], sys.argv[3]
BLUE, ORANGE, AQUA, INK, MUTED, GRID = '#2a78d6', '#eb6834', '#1baf7a', '#0b0b0b', '#52514e', '#e4e3df'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED,
                     'axes.linewidth': 0.6, 'pdf.fonttype': 42, 'axes.titlesize': 8, 'axes.titleweight': 'bold'})
def lab(ax, s, x=-0.14): ax.text(x, 1.06, s, transform=ax.transAxes, fontsize=10, fontweight='bold', va='bottom', color=INK)
def grid(ax, axis='y'): ax.grid(axis=axis, color=GRID, lw=0.6); ax.set_axisbelow(True)

# ---------- Figure 2: species sort
P = pd.read_csv(f'{D}/q4_species_pref.tsv', sep='\t'); bc = json.load(open(f'{D}/bc_by_pairtype.json'))
excluded=set(Path(D,'excluded_genomes.txt').read_text().split())
P=P[~P.mag.isin(excluded)]
fig, ax = plt.subplots(2, 2, figsize=(7.0, 6.4)); ax = ax.ravel()
for a, k, t, l in zip(ax, ['RS', 'RD', 'DS'], ['Root-adjacent vs surface', 'Root-adjacent vs shallow subsurface', 'Shallow subsurface vs surface'], 'abc'):
    ok = (P[f'{k}_A_n'] >= 5) & (P[f'{k}_B_n'] >= 5); x, y = P.loc[ok, f'{k}_A'], P.loc[ok, f'{k}_B']
    a.hexbin(x, y, gridsize=38, extent=(-4, 4, -4, 4), cmap='Blues', mincnt=1, bins='log', linewidths=0)
    a.axhline(0, color=MUTED, lw=0.4); a.axvline(0, color=MUTED, lw=0.4); a.set_xlim(-4, 4); a.set_ylim(-4, 4); a.set_aspect('equal')
    a.set_title(t); a.set_xlabel('Preference, site half 1 (log$_{10}$ abundance ratio)'); a.set_ylabel('Preference, site half 2'); lab(a, l)
    a.text(0.05, 0.93, f'r = {np.corrcoef(x, y)[0, 1]:.2f}\n{ok.sum():,} species', transform=a.transAxes, va='top', fontsize=7, color=INK)
a = ax[3]; keys = ['replicate', 'compartment', 'visit', 'site<50km', 'site50-200', 'site>200']
names = ['Repli-\ncates', 'Other\ncompart-\nment', 'Other\nvisit', 'Other\nsite\n<50 km', 'Other\nsite 50-\n200 km', 'Other\nsite\n>200 km']
bp = a.boxplot([bc[k] for k in keys], widths=0.55, patch_artist=True, showfliers=False, medianprops={'color': INK, 'lw': 1.2},
               boxprops={'facecolor': '#9ec5f4', 'edgecolor': BLUE, 'lw': 0.7}, whiskerprops={'color': BLUE, 'lw': 0.7}, capprops={'color': BLUE, 'lw': 0.7})
for i, k in enumerate(keys): a.text(i + 1, 1.03, f'{np.median(bc[k]):.2f}', ha='center', fontsize=7, color=INK)
a.set_xticks(range(1, 7)); a.set_xticklabels(names, fontsize=7); a.set_ylim(0, 1.1); a.set_ylabel('Bray-Curtis dissimilarity'); a.set_title('Community difference by pair type'); grid(a); lab(a, 'd')
fig.tight_layout(w_pad=1.5, h_pad=1.5); fig.savefig(f'{O}/fig_sorting_species.pdf'); fig.savefig(f'{O}/fig_sorting_species.png', dpi=200); plt.close(fig)

# ---------- Figure 4: evidence for families without assigned function
Q = pd.read_csv(f'{RES}/neighbour_calls_by_family.tsv.gz', sep='\t'); K = Q[Q.cls == 'known function']; K = K.assign(ok=K.pcat == K.true, b=pd.cut(K.f, [0, .5, 1, 1.5, 2, 3, 1e9]))
acc = K.groupby('b', observed=True).ok.mean() * 100
fig, ax = plt.subplots(2, 2, figsize=(7.0, 5.6)); ax = ax.ravel()
a = ax[0]; a.plot(range(6), acc.values, '-o', color=BLUE, lw=2, ms=5); a.axhline(7, color=MUTED, lw=0.8, ls=(0, (4, 3))); a.text(5.2, 9, 'chance', ha='right', fontsize=6.5, color=MUTED)
for i, v in enumerate(acc.values): a.text(i, v + 4, f'{v:.0f}', ha='center', fontsize=6.5)
a.set_xticks(range(6)); a.set_xticklabels(['<0.5', '0.5-1', '1-1.5', '1.5-2', '2-3', '>3'], fontsize=6.5); a.set_xlabel('Weight of neighbour evidence'); a.set_ylabel('Correct functional category (%)\nknown families treated as unknown'); a.set_ylim(0, 100); grid(a); lab(a, 'a')
a = ax[1]; x = np.arange(2); w = 0.36
calls = []
for f, sh in [(1, 0.7), (2, 0.9)]:
    B = Q[(Q.f >= f) & (Q.share >= sh)]; T = B[B.cls == 'known function']
    calls.append((int((B.cls == 'match but no function').sum()), int((B.cls == 'unknown (no database match)').sum()), round(100 * (T.pcat == T.true).mean())))
a.bar(x - w / 2, [c[0] for c in calls], w, color=ORANGE, label='Database match, no function'); a.bar(x + w / 2, [c[1] for c in calls], w, color=AQUA, label='No database match')
for i, (u, v, _) in enumerate(calls): a.text(i - w / 2, u * 1.15, f'{u:,}', ha='center', fontsize=6.5); a.text(i + w / 2, v * 1.15, f'{v:,}', ha='center', fontsize=6.5)
a.set_yscale('log'); a.set_ylim(10, 200000); a.set_xticks(x); a.set_xticklabels([f'Permissive rule\n({calls[0][2]}% correct)', f'Strict rule\n({calls[1][2]}% correct)'], fontsize=6.5); a.set_ylabel('Families with a category call'); a.legend(frameon=False, fontsize=6.3, loc='upper right'); grid(a); lab(a, 'b')
print('neighbour calls (unassigned, dark, accuracy %):', calls)
a = ax[2]; v = pd.read_csv(f'{RES}/composition_by_class.tsv',sep='\t').set_index('class').loc[['known function','match, no function','no database match'],'share_pct'].to_numpy(); a.bar(range(3), v, 0.6, color=[BLUE, ORANGE, AQUA])
for i in range(3): a.text(i, v[i] + 0.08, f'{v[i]:.2f}%', ha='center', fontsize=6.5)
a.set_xticks(range(3)); a.set_xticklabels(['Known\nfunction', 'Match, no\nfunction', 'No\nmatch'], fontsize=6.5); a.set_ylabel('Hydrophilic, glycine-rich\nproteins (%)'); a.set_ylim(0, 4); grid(a); lab(a, 'c')
H = pd.read_csv(f'{D}/hydro_by_genome.tsv', sep='\t'); H = H[~H.genome.isin(excluded)].copy(); H['n'] = H.n_lt100 + H.n_100_199 + H.n_ge200; H = H[H.n >= 500]; H['share'] = 100 * (H.h_lt100 + H.h_100_199 + H.h_ge200) / H.n
a = ax[3]; sets = ['eq_soil', 'spire_hot_desert_soil', 'spire_cold_soil_polar', 'spire_other_soil']
a.boxplot([H.loc[H.set == k, 'share'] for k in sets], widths=0.55, patch_artist=True, showfliers=False, medianprops={'color': INK, 'lw': 1.2},
          boxprops={'facecolor': '#9ec5f4', 'edgecolor': BLUE, 'lw': 0.7}, whiskerprops={'color': BLUE, 'lw': 0.7}, capprops={'color': BLUE, 'lw': 0.7})
for i, k in enumerate(sets): a.text(i + 1, 1.9, f'{H.loc[H.set == k, "share"].median():.2f}%\nn={int((H.set == k).sum()):,}', ha='center', fontsize=6.5, va='top')
a.set_xticks(range(1, 5)); a.set_xticklabels(['Rub\' al-Khali', 'Hot desert\nsoil (public)', 'Cold and polar\nsoil (public)', 'Other soil\n(public)'], fontsize=6.5)
a.set_ylim(0, 1.95); a.set_ylabel('Hydrophilic, glycine-rich\nproteins per genome (%)'); grid(a); lab(a, 'd')
fig.tight_layout(w_pad=1.5, h_pad=1.5); fig.savefig(f'{O}/fig_sorting_unknown.pdf'); fig.savefig(f'{O}/fig_sorting_unknown.png', dpi=200); plt.close(fig)
