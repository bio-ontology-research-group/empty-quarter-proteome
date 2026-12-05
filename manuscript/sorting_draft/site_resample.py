#!/usr/bin/env python3
"""Uncertainty of habitat markers from the sampled sites. One draw: resample sites, recompute the habitat preference
of every species from the resampled sites (as in q4_pref.py), then run the main marker model (habitat_markers.py,
GTDB family stratum, completeness, contamination and genome size removed from both sides) and the tree model
(tree_markers.py) on these preferences.
Usage: site_resample.py IN OUT DRAW
 DRAW 0            all sites once (reproduces the published preferences)
 DRAW 1..100       sites drawn with replacement
 DRAW 101..200     blocks of six neighbouring sites along the transect drawn with replacement
 DRAW 301, 302     all sites, pseudocount 1e-5 and 1e-7 (published: 1e-6)
 DRAW 303          all sites, preference from samples in which the species is detected in both compartments
 DRAW 311..315     all sites, campaign 1..5 left out
IN holds: sample_by_mag_coverm_relative_abundance.npz, design.tsv, mag_index.tsv, og_by_species.tsv.gz,
genome_traits.tsv, taxonomy_r232.tsv, bac120.tree, ar53.tree, habitat_markers.py, tree_markers.py"""
import sys, os, subprocess, numpy as np, pandas as pd, scipy.sparse as sp
IN, OUT, DRAW = sys.argv[1], sys.argv[2], int(sys.argv[3])
W = f'{OUT}/d{DRAW:03d}'; os.makedirs(W, exist_ok=True)
z = np.load(f'{IN}/sample_by_mag_coverm_relative_abundance.npz', allow_pickle=True)
X = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape'])).toarray()
D = pd.read_csv(f'{IN}/design.tsv', sep='\t', low_memory=False); D = D[D.included.astype(str).str.lower().isin(['true', '1'])]
mags = pd.read_csv(f'{IN}/mag_index.tsv', sep='\t').mag_id.values
D = D[D.compartment.isin(['Surface', 'Deep', 'RootAdjacent'])].copy(); D['site'] = D.site.astype(int)
if 311 <= DRAW <= 315: D = D[D.trip != f'trip{DRAW - 310}']
X = X[D.sample_index.values]; D = D.reset_index(drop=True)
ps = {301: 1e-5, 302: 1e-7}.get(DRAW, 1e-6); L = np.log10(X + ps)
units = {}
for (s, t, c), ix in D.groupby(['site', 'trip', 'compartment']).indices.items():
    units.setdefault(s, {}).setdefault(t, {})[c] = (L[ix].mean(0), (X[ix] > 0).any(0), X[ix].mean(0))
sites = np.array(sorted(D.site.unique())); rng = np.random.default_rng(1000 + DRAW)
if 1 <= DRAW <= 100: draw = rng.choice(sites, len(sites), replace=True)
elif 101 <= DRAW <= 200:
    km = D.groupby('site').transect_km.mean().reindex(sites).values; order = sites[np.argsort(km)]
    blocks = [order[i:i + 6] for i in range(0, len(order), 6)]; draw = np.concatenate([blocks[i] for i in rng.integers(0, len(blocks), len(blocks))])
else: draw = sites
both = DRAW == 303
persite = {}
def site_pref(s, c1, c2):
    d = []; m = []
    for t, u in units[s].items():
        if c1 in u and c2 in u:
            d.append(u[c1][0] - u[c2][0]); m.append((u[c1][1] & u[c2][1]) if both else (u[c1][1] | u[c2][1]))
    if not d: return None
    d = np.array(d); m = np.array(m); n = m.sum(0)
    return np.where(n > 0, (d * m).sum(0) / np.maximum(n, 1), np.nan)
out = pd.DataFrame({'mag': mags})
for c1, c2 in [('RootAdjacent', 'Surface'), ('RootAdjacent', 'Deep'), ('Deep', 'Surface')]:
    k = f'{c1[0]}{c2[0]}'; cache = {s: site_pref(s, c1, c2) for s in np.unique(draw)}
    per = np.array([cache[s] for s in draw if cache[s] is not None]); n = np.isfinite(per).sum(0)
    with np.errstate(all='ignore'): out[f'{k}_all'] = np.nanmean(per, 0)
    out[f'{k}_all_n'] = n
sm = {s: np.mean([v for u in units[s].values() for v in [np.mean([u[c][2] for c in u], 0)]], 0) for s in np.unique(draw)}
kms = D.groupby('site').transect_km.mean()
M = np.array([X[D.index[D.site == s]].mean(0) for s in draw]); kk = np.array([kms[s] for s in draw])
out['km_all'] = (M * kk[:, None]).sum(0) / np.maximum(M.sum(0), 1e-30); out['km_all_nsite'] = (M > 0).sum(0)
out.loc[out.km_all_nsite == 0, 'km_all'] = np.nan
exfile = f'{IN}/excluded_genomes.txt'
if os.path.exists(exfile):
    excluded = {x.strip() for x in open(exfile) if x.strip()}
    for k in ['RS', 'RD', 'DS', 'km']:
        out.loc[out.mag.isin(excluded), f'{k}_all'] = np.nan
os.makedirs(f'{W}/in', exist_ok=True); out.to_csv(f'{W}/in/q4_species_pref.tsv', sep='\t', index=False, float_format='%.6g')
for f in ['og_by_species.tsv.gz', 'genome_traits.tsv', 'taxonomy_r232.tsv']:
    if not os.path.exists(f'{W}/in/{f}'): os.symlink(os.path.abspath(f'{IN}/{f}'), f'{W}/in/{f}')
py = sys.executable
with open(f'{W}/main.log', 'w') as lg:
    subprocess.run([py, f'{IN}/habitat_markers.py', f'{W}/in', f'{W}/main', '--cov', 'completeness,contamination,size', '--cov-both', '--perm', '0', '--splits', '0'], stdout=lg, stderr=subprocess.STDOUT, check=True)
with open(f'{W}/tree.log', 'w') as lg:
    subprocess.run([py, f'{IN}/tree_markers.py', f'{W}/in', f'{IN}/bac120.tree', f'{IN}/ar53.tree', f'{W}/main.tsv.gz', f'{W}/tree'], stdout=lg, stderr=subprocess.STDOUT, check=True)
print('done', DRAW, flush=True)
