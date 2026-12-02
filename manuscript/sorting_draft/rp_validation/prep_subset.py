#!/usr/bin/env python3
"""Inputs for comparing robust_permutration.py with the released R code (repermulize) on a subset of the real families.

For each habitat variable the subset holds: the families whose robust-permutration q value in the published run
(rp_real.tsv.gz, no adaptive shrinkage, seed 17) lies between 0.01 and 0.2 (at most BAND_CAP, drawn at random),
N_EXTREME random families with q < 0.01 and N_EXTREME with q > 0.5, and every family that is one of the 1,295
candidate habitat markers (habitat_marker_candidates.tsv.gz) for that variable.

It also writes the species of each variable exactly as robust_permutration.run_variable selects them (finite
preference from at least ten sites, completeness known, standard error finite and positive, tip of a tree), with
their preference and standard error, and one tree in which the bacterial and archaeal trees hang from a new root on
branches of length JOIN (the released R code takes a single tree).

Usage (as run on 2 December 2026):
  prep_subset.py IN SE_TSV RP_REAL MARKERS OUTDIR [--band-cap 3000] [--n-extreme 500] [--join 10] [--seed 20261202]
IN holds q4_species_pref.tsv, genome_traits.tsv, og_by_species.tsv.gz, bac120.tree, ar53.tree (as for
robust_permutration.py); SE_TSV is the output of species_pref_se.py (columns mag, se_RS, se_RD, se_DS, se_km).
IN also holds taxonomy_r232.tsv (GTDB domain of the species in both trees).
Outputs in OUTDIR: subset.tsv, pcut.tsv, pheno_<VAR>.tsv, joined.tree, duplicate_tips.tsv, og_subset.tsv.gz."""
import argparse, gzip, os, numpy as np, pandas as pd
from Bio import Phylo

VARS = {'RS': ('RS_all', 'RS_all_n'), 'RD': ('RD_all', 'RD_all_n'), 'DS': ('DS_all', 'DS_all_n'), 'km': ('km_all', 'km_all_nsite')}

ap = argparse.ArgumentParser()
for a in ('IN', 'se', 'rp', 'markers', 'out'): ap.add_argument(a)
ap.add_argument('--band-cap', type=int, default=3000); ap.add_argument('--n-extreme', type=int, default=500)
ap.add_argument('--join', type=float, default=10.0); ap.add_argument('--seed', type=int, default=20261202)
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); rng = np.random.default_rng(a.seed)

R = pd.read_csv(a.rp, sep='\t', index_col=0)
M = pd.read_csv(a.markers, sep='\t')
rows, pc = [], []
for v in VARS:
    q, p = R['q_' + v], R['p_' + v]
    pc.append(dict(var=v, pcut=float(p[q < 0.05].max()), tested=int(q.notna().sum()), sig=int((q < 0.05).sum())))
    pick = {}
    band = q.index[(q >= 0.01) & (q <= 0.2)].to_numpy()
    if len(band) > a.band_cap: band = rng.choice(band, a.band_cap, replace=False)
    for og in band: pick[og] = 'band'
    for lab, idx in (('clear_sig', q.index[q < 0.01]), ('clear_null', q.index[q > 0.5])):
        idx = idx.to_numpy(); idx = rng.choice(idx, min(a.n_extreme, len(idx)), replace=False)
        for og in idx: pick.setdefault(og, lab)
    mk = M[M.variable == v].set_index('family')
    for og in mk.index: pick.setdefault(og, 'marker_only')
    for og, s in pick.items():
        rows.append(dict(og=og, var=v, stratum=s, t_paper=R.at[og, 't_' + v], p_paper=R.at[og, 'p_' + v], q_paper=R.at[og, 'q_' + v],
                         nnull_paper=R.at[og, 'nnull_' + v], marker=og in mk.index,
                         marker_dir=(mk.at[og, 'direction'] if og in mk.index else '')))
S = pd.DataFrame(rows); S.to_csv(f'{a.out}/subset.tsv', sep='\t', index=False)
pd.DataFrame(pc).to_csv(f'{a.out}/pcut.tsv', sep='\t', index=False)
print(S.groupby(['var', 'stratum']).size().unstack(), '\nmarkers in subset', S.marker.sum())

# species per variable, as robust_permutration.run_variable selects them
T = pd.read_csv(f'{a.IN}/genome_traits.tsv', sep='\t', low_memory=False).set_index('mag')
P = pd.read_csv(f'{a.IN}/q4_species_pref.tsv', sep='\t').set_index('mag')
SE = pd.read_csv(a.se, sep='\t').set_index('mag')
phylos = [Phylo.read(f'{a.IN}/{t}', 'newick') for t in ('bac120.tree', 'ar53.tree')]
tips = set(c.name for ph in phylos for c in ph.get_terminals())
for v, (col, ncol) in VARS.items():
    se = SE['se_' + v].to_dict()
    ok = P[col].notna() & np.isfinite(P[col]) & (P[ncol] >= 10)
    sel = [m for m in P.index[ok] if m in T.index and pd.notna(T.completeness.get(m, np.nan)) and np.isfinite(se.get(m, np.nan)) and se.get(m, 0) > 0 and m in tips]
    pd.DataFrame({'mag': sel, 'y': P.loc[sel, col].to_numpy(), 'se': [se[m] for m in sel]}).to_csv(f'{a.out}/pheno_{v}.tsv', sep='\t', index=False, float_format='%.17g')
    print(v, 'species', len(sel))

# joined tree. Five species of sample 48PRr1 are tips of both trees; each is kept only in the tree of its GTDB domain
# (taxonomy_r232.tsv in IN), otherwise a single tree would carry duplicate tip labels.
from Bio.Phylo.BaseTree import Clade, Tree as PTree
tax = pd.read_csv(f'{a.IN}/taxonomy_r232.tsv', sep='\t').set_index('genome').iloc[:, -1].str.split(';').str[0]
names = [set(c.name for c in ph.get_terminals()) for ph in phylos]; dup = names[0] & names[1]
for m in sorted(dup):
    wrong = 1 if tax.get(m, '') == 'd__Bacteria' else 0
    phylos[wrong].prune(m); print('duplicate tip', m, tax.get(m, ''), 'removed from', ('bac120', 'ar53')[wrong])
for ph in phylos: ph.root.branch_length = a.join
Phylo.write(PTree(root=Clade(clades=[ph.root for ph in phylos], branch_length=0.0), rooted=True), f'{a.out}/joined.tree', 'newick',
            format_branch_length='%1.6g')
pd.DataFrame({'mag': sorted(dup), 'domain': [tax.get(m, '') for m in sorted(dup)]}).to_csv(f'{a.out}/duplicate_tips.tsv', sep='\t', index=False)

keep = set(S.og)
with gzip.open(f'{a.IN}/og_by_species.tsv.gz', 'rt') as f, gzip.open(f'{a.out}/og_subset.tsv.gz', 'wt') as g:
    for l in f:
        if l.split('\t', 1)[0] in keep: g.write(l)
