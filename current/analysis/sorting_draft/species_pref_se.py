#!/usr/bin/env python3
"""Standard error of the habitat preference of every species, for the per-species measurement error of the robust
permutration test. The preferences are recomputed exactly as in site_resample.py (draw 0 reproduces the published
values) from 200 draws of the 59 sites with replacement; the standard error is the standard deviation over draws.
Usage: species_pref_se.py IN OUT_TSV [NDRAW=200]"""
import sys, numpy as np, pandas as pd, scipy.sparse as sp
IN, OUT = sys.argv[1], sys.argv[2]; ND = int(sys.argv[3]) if len(sys.argv) > 3 else 200
z = np.load(f'{IN}/sample_by_mag_coverm_relative_abundance.npz', allow_pickle=True)
X = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape'])).toarray()
D = pd.read_csv(f'{IN}/design.tsv', sep='\t', low_memory=False); D = D[D.included.astype(str).str.lower().isin(['true', '1'])]
mags = pd.read_csv(f'{IN}/mag_index.tsv', sep='\t').mag_id.values
D = D[D.compartment.isin(['Surface', 'Deep', 'RootAdjacent'])].copy(); D['site'] = D.site.astype(int)
X = X[D.sample_index.values]; D = D.reset_index(drop=True); L = np.log10(X + 1e-6)
units = {}
for (s, t, c), ix in D.groupby(['site', 'trip', 'compartment']).indices.items():
    units.setdefault(s, {}).setdefault(t, {})[c] = (L[ix].mean(0), (X[ix] > 0).any(0))
sites = np.array(sorted(D.site.unique())); kms = D.groupby('site').transect_km.mean()
def site_pref(s, c1, c2):
    d = []; m = []
    for t, u in units[s].items():
        if c1 in u and c2 in u: d.append(u[c1][0] - u[c2][0]); m.append(u[c1][1] | u[c2][1])
    if not d: return None
    d = np.array(d); m = np.array(m); n = m.sum(0)
    return np.where(n > 0, (d * m).sum(0) / np.maximum(n, 1), np.nan)
cache = {k: {s: site_pref(s, c1, c2) for s in sites} for k, c1, c2 in [('RS', 'RootAdjacent', 'Surface'), ('RD', 'RootAdjacent', 'Deep'), ('DS', 'Deep', 'Surface')]}
SM = {s: X[D.index[D.site == s]].mean(0) for s in sites}
def prefs(draw):
    o = {}
    for k, c in cache.items():
        per = np.array([c[s] for s in draw if c[s] is not None])
        with np.errstate(all='ignore'): o[k] = np.nanmean(per, 0)
    M = np.array([SM[s] for s in draw]); kk = np.array([kms[s] for s in draw])
    km = (M * kk[:, None]).sum(0) / np.maximum(M.sum(0), 1e-30); km[(M > 0).sum(0) == 0] = np.nan; o['km'] = km
    return o
full = prefs(sites); rng = np.random.default_rng(4242); acc = {k: [] for k in full}
for i in range(ND):
    o = prefs(rng.choice(sites, len(sites), replace=True))
    for k in o: acc[k].append(o[k])
out = pd.DataFrame({'mag': mags})
for k in full:
    A = np.array(acc[k])
    with np.errstate(all='ignore'): out[f'pref_{k}'] = full[k]; out[f'se_{k}'] = np.nanstd(A, 0, ddof=1); out[f'ndraw_{k}'] = np.isfinite(A).sum(0)
out.to_csv(OUT, sep='\t', index=False, float_format='%.6g'); print(out.describe().T.to_string())
