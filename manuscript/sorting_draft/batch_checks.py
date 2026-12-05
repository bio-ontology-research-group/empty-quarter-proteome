#!/usr/bin/env python3
"""Laboratory batch against visit and compartment. Extraction kit, library kit and sequencing run of every shotgun
library come from the laboratory records (master-sheet-20261124/derived/library_batches.tsv). A library's batch is
the combination of the three; libraries without a recorded kit form their own level.
(A) Bray-Curtis dissimilarity of relative abundances for pairs of samples: replicates (same site, visit and
    compartment), compartments of the same site and visit, and visits of the same site and compartment, each split
    by whether the two libraries share the batch; differences with 95% intervals from resampling sites.
(B) Variance of centred log abundance (species in at least 10% of samples) explained by visit within site, without
    and with the three batch factors in the model, separately for each compartment (multivariate R2 from least
    squares; unique share of visit = R2 of the full model minus R2 without visit).
(C) Compartment preferences of species (as in site_resample.py) computed only from replicates of a site and visit
    whose libraries share one batch in both compartments, and from a model with batch: log abundance on site-visit,
    compartment and the three batch factors; agreement with the published preferences, and an input folder for the
    screen and the tree test on the within-batch preferences.
Usage: batch_checks.py IN LIBRARY_BATCHES OUT"""
import sys, os, numpy as np, pandas as pd, scipy.sparse as sp
IN, LB, OUT = sys.argv[1:4]; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(11)
z = np.load(f'{IN}/sample_by_mag_coverm_relative_abundance.npz', allow_pickle=True)
X = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape'])).toarray()
D = pd.read_csv(f'{IN}/design.tsv', sep='\t', low_memory=False); D = D[D.included.astype(str).str.lower().isin(['true', '1'])]
D = D[D.compartment.isin(['Surface', 'Deep', 'RootAdjacent'])].copy(); D['site'] = D.site.astype(int)
from pathlib import Path
excluded=set((Path(IN)/"excluded_genomes.txt").read_text().split())
mags = pd.read_csv(f'{IN}/mag_index.tsv', sep='\t').mag_id.values
soil=~np.isin(mags,list(excluded))
X=X[:,soil]; mags=mags[soil]
L = pd.read_csv(LB, sep='\t'); L = L[(L.assay == 'shotgun') & (~L.is_control.astype(bool))].drop_duplicates('library_id')   # first run for re-sequenced libraries
L['ext'] = L.extraction_kit.fillna('not recorded'); L['lib'] = L.library_kit.fillna('not recorded'); L['run'] = L.run_number.astype('Int64').astype(str).replace('<NA>', 'unknown')
D = D.merge(L[['library_id', 'ext', 'lib', 'run']], left_on='sample_id', right_on='library_id', how='left')
print('samples', len(D), 'with laboratory record', D.ext.notna().sum(), flush=True)
D[['ext', 'lib', 'run']] = D[['ext', 'lib', 'run']].fillna('not recorded'); D['batch'] = D.ext + ' | ' + D.lib + ' | run ' + D.run
X = X[D.sample_index.values]; D = D.reset_index(drop=True)
print(pd.crosstab(D.batch, D.trip).to_string(), flush=True)
# ---------------------------------------------------------------- (A) pairs
R = X / np.maximum(X.sum(1, keepdims=True), 1e-30)
idx = np.triu_indices(len(D), 1); i, j = idx
same_site = D.site.values[i] == D.site.values[j]; same_trip = D.trip.values[i] == D.trip.values[j]; same_comp = D.compartment.values[i] == D.compartment.values[j]
typ = np.where(same_site & same_trip & same_comp, 'replicates', np.where(same_site & same_trip, 'compartments, same site and visit', np.where(same_site & same_comp, 'visits, same site and compartment', '')))
keep = typ != ''; i, j, typ = i[keep], j[keep], typ[keep]
bc = np.array([np.abs(R[a] - R[b]).sum() / np.maximum((R[a] + R[b]).sum(), 1e-30) for a, b in zip(i, j)])
P = pd.DataFrame(dict(type=typ, bc=bc, site=D.site.values[i], same_batch=D.batch.values[i] == D.batch.values[j], same_run=D.run.values[i] == D.run.values[j],
                      same_ext=D.ext.values[i] == D.ext.values[j], same_lib=D.lib.values[i] == D.lib.values[j], trips=D.trip.values[i] + '-' + D.trip.values[j]))
P.to_csv(f'{OUT}/pairs_bray_curtis.tsv.gz', sep='\t', index=False, float_format='%.4g')
rows = []
for t, g in P.groupby('type'):
    for fac in ['same_batch', 'same_run', 'same_ext', 'same_lib']:
        a = g[g[fac]]; b = g[~g[fac]]
        if len(a) < 5 or len(b) < 5: continue
        sites = g.site.unique(); bs = []
        for _ in range(1000):
            s = rng.choice(sites, len(sites)); gg = pd.concat([g[g.site == x] for x in s])
            if gg[fac].all() or (~gg[fac]).all(): continue
            bs.append(gg[~gg[fac]].bc.median() - gg[gg[fac]].bc.median())
        rows.append(dict(type=t, factor=fac, n_same=len(a), n_diff=len(b), median_same=a.bc.median(), median_diff=b.bc.median(), diff=b.bc.median() - a.bc.median(),
                         lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5)))
A = pd.DataFrame(rows); A.to_csv(f'{OUT}/pairs_bray_curtis_summary.tsv', sep='\t', index=False, float_format='%.4g'); print(A.round(3).to_string(index=False), flush=True)
# ---------------------------------------------------------------- (B) variance explained by visit, with and without batch
Lg = np.log10(X + 1e-6)
def dummies(s): return pd.get_dummies(s, drop_first=True).to_numpy(float)
def r2(Y, M):
    M = np.column_stack([np.ones(len(Y)), M]); b = np.linalg.lstsq(M, Y, rcond=None)[0]; E = Y - M @ b
    return 1 - (E ** 2).sum() / ((Y - Y.mean(0)) ** 2).sum()
rows = []
for comp in ['Surface', 'Deep', 'RootAdjacent', 'all']:
    m = (D.compartment == comp).to_numpy() if comp != 'all' else np.ones(len(D), bool); d = D[m]
    Y = Lg[m]; Y = Y[:, (X[m] > 0).mean(0) >= 0.1]; Y = Y - Y.mean(0)
    S = dummies(d.site.astype(str)); V = dummies(d.trip); C = dummies(d.compartment) if comp == 'all' else np.zeros((len(d), 0)); B = np.column_stack([dummies(d.ext), dummies(d.lib), dummies(d.run)])
    r_s = r2(Y, np.column_stack([S, C])); r_sv = r2(Y, np.column_stack([S, C, V])); r_sb = r2(Y, np.column_stack([S, C, B])); r_svb = r2(Y, np.column_stack([S, C, V, B]))
    rows.append(dict(compartment=comp, samples=len(d), species=Y.shape[1], r2_site=r_s, visit_given_site=r_sv - r_s, batch_given_site=r_sb - r_s,
                     visit_unique_given_site_batch=r_svb - r_sb, batch_unique_given_site_visit=r_svb - r_sv, r2_full=r_svb,
                     rank_batch=np.linalg.matrix_rank(np.column_stack([np.ones(len(d)), S, C, V, B])) - np.linalg.matrix_rank(np.column_stack([np.ones(len(d)), S, C, V]))))
Bv = pd.DataFrame(rows); Bv.to_csv(f'{OUT}/variance_visit_batch.tsv', sep='\t', index=False, float_format='%.4g'); print(Bv.round(3).to_string(index=False), flush=True)
# ---------------------------------------------------------------- (C) preferences within one batch and with batch in the model
units = {}
for (s, t, c), g in D.groupby(['site', 'trip', 'compartment']): units.setdefault(s, {}).setdefault(t, {})[c] = g
def pref(c1, c2, within):
    per = []; used = 0; total = 0
    for s in sorted(units):
        d = []; msk = []
        for t, u in units[s].items():
            if c1 in u and c2 in u:
                a, b = u[c1], u[c2]; total += 1
                if within:
                    common = sorted(set(a.batch) & set(b.batch), key=lambda x: (-((a.batch == x).sum() + (b.batch == x).sum()),x))
                    if not common: continue
                    a = a[a.batch == common[0]]; b = b[b.batch == common[0]]
                used += 1; ia, ib = a.index.values, b.index.values
                d.append(Lg[ia].mean(0) - Lg[ib].mean(0)); msk.append((X[ia] > 0).any(0) | (X[ib] > 0).any(0))
        if not d: continue
        d = np.array(d); msk = np.array(msk); n = msk.sum(0)
        per.append(np.where(n > 0, (d * msk).sum(0) / np.maximum(n, 1), np.nan))
    per = np.array(per)
    with np.errstate(all='ignore'): return np.nanmean(per, 0), np.isfinite(per).sum(0), used, total
Q = pd.read_csv(f'{IN}/q4_species_pref.tsv', sep='\t').set_index('mag').reindex(mags); out = Q.copy(); rows = []
for k, c1, c2 in [('RS', 'RootAdjacent', 'Surface'), ('RD', 'RootAdjacent', 'Deep'), ('DS', 'Deep', 'Surface')]:
    full, nf, _, _ = pref(c1, c2, False); wb, nw, used, total = pref(c1, c2, True)
    # model with batch: log abundance ~ site-visit + compartment + batch factors, on the samples of the two compartments
    m = D.compartment.isin([c1, c2]).to_numpy(); d = D[m]; Y = Lg[m]
    SV = dummies(d.site.astype(str) + '_' + d.trip); C = (d.compartment == c1).to_numpy(float)[:, None]; B = np.column_stack([dummies(d.ext), dummies(d.lib), dummies(d.run)])
    def coef(M): M = np.column_stack([np.ones(len(d)), C, M]); return np.linalg.lstsq(M, Y, rcond=None)[0][1]
    b0 = coef(SV); b1 = coef(np.column_stack([SV, B]))
    ok = (nf >= 10) & (nw >= 10) & np.isfinite(full) & np.isfinite(wb); okm = nf >= 10
    rows.append(dict(contrast=k, site_visits_total=total, site_visits_same_batch=used, species_10_sites=int(ok.sum()), r_within_batch_vs_published=np.corrcoef(full[ok], wb[ok])[0, 1],
                     same_sign_within_batch=float(np.mean(np.sign(full[ok]) == np.sign(wb[ok]))),
                     r_model_with_vs_without_batch=np.corrcoef(b0[okm], b1[okm])[0, 1], same_sign_model=float(np.mean(np.sign(b0[okm]) == np.sign(b1[okm]))),
                     same_sign_model_strong=float(np.mean((np.sign(b0[okm]) == np.sign(b1[okm]))[np.abs(b0[okm]) > 1])), slope_with_on_without=float(np.polyfit(b0[okm], b1[okm], 1)[0])))
    out[f'{k}_all'] = wb; out[f'{k}_all_n'] = nw
R2 = pd.DataFrame(rows); R2.to_csv(f'{OUT}/preferences_batch.tsv', sep='\t', index=False, float_format='%.4g'); print(R2.round(3).to_string(index=False), flush=True)
os.makedirs(f'{OUT}/within_batch_in', exist_ok=True); out.reset_index().rename(columns={'index': 'mag'}).to_csv(f'{OUT}/within_batch_in/q4_species_pref.tsv', sep='\t', index=False, float_format='%.6g')
for f in ['og_by_species.tsv.gz', 'genome_traits.tsv', 'taxonomy_r232.tsv']:
    if not os.path.exists(f'{OUT}/within_batch_in/{f}'): os.symlink(os.path.realpath(f'{IN}/{f}'), f'{OUT}/within_batch_in/{f}')
print('done')
