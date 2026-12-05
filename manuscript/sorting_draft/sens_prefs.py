#!/usr/bin/env python3
"""Habitat preferences of the species genomes for the sensitivity analyses of the revision (2 Dec 2026).

The preferences are computed exactly as in site_resample.py draw 0 (which reproduces q4_species_pref.tsv): log10
abundance with pseudocount 1e-6, mean over replicate samples of a site, visit and compartment; difference between two
compartments for each visit at which both were sampled and the species was detected in at least one of them; mean
over visits within a site, then over sites. Transect position is the abundance-weighted mean position of the sites.
Options change one element at a time and write an input folder for habitat_markers.py, tree_markers.py and
robust_permutration.py (q4_species_pref.tsv plus links to the other inputs).

Usage: sens_prefs.py IN OUTDIR [options]
IN holds sample_by_mag_coverm_relative_abundance.npz, design.tsv, mag_index.tsv, q4_species_pref.tsv (published),
og_by_species.tsv.gz, genome_traits.tsv, taxonomy_r232.tsv, bac120.tree, ar53.tree.
Options
  --batches FILE           laboratory batch table (library_batches.tsv; needed for --within-batch and --thin-batch)
  --within-batch           compartment preferences from the replicates of the batch that both compartments of a visit
                           share (as batch_checks.py; ties between batches broken alphabetically)
  --drop-unknown-kit       with --within-batch: libraries without a recorded extraction kit are left out (instead of
                           forming one shared level)
  --thin-batch SEED        visit-count-matched thinning: for every contrast and site, drop at random as many visits as
                           the within-batch restriction drops there; all replicates of the kept visits are used
  --block B --seed S       draw blocks of B neighbouring sites along the transect with replacement (as site_resample.py
                           draws 101-200 with B = 6); transect position recomputed from the drawn sites
  --transform log|clr|clrdet   log10(x + 1e-6) (published); centred log ratio over all species of a sample
                           (log10(x + 1e-6) minus its sample mean); centred log ratio with the reference computed from the
                           species detected in the sample only
  --refined DIR            use the Bowtie2/CoverM v0.6.1 depth product (DIR/coverage/<sample>.tsv) instead of the CoverM
                           v0.7.0 relative abundance; a genome is present when at least --gate (default 0.1) of it is
                           covered; abundance = mean depth of the genome over the summed mean depth of the library
  --renorm                 divide every sample by its sum (share of the mapped, catalogue-assigned abundance)
  --shift C                add C to every compartment preference (check of invariance)
  --exclude FILE           genome ids whose preferences are set to missing (they then enter no test)
  --published              start from the published q4_species_pref.tsv of IN (for --exclude and --shift only)
  --root-only              estimate transect position from root-adjacent libraries only
  --balance-visits         give visits equal weight within each site for transect position
  --drop-trip N            omit campaign N from all preferences
  --keep-km                explicitly retain the input transect position (diagnostic only)
  --denominators FILE      write, per species and variable, the number of sites and visits behind the preference
Seeds: thinning rng(500000 + SEED); blocks rng(700000 + 1000 * B + SEED).
Commands used: see sensitivity/README.txt."""
import sys, os, argparse, numpy as np, pandas as pd, scipy.sparse as sp

ap = argparse.ArgumentParser()
ap.add_argument('IN'); ap.add_argument('OUT')
ap.add_argument('--batches'); ap.add_argument('--within-batch', action='store_true'); ap.add_argument('--drop-unknown-kit', action='store_true')
ap.add_argument('--thin-batch', type=int); ap.add_argument('--block', type=int); ap.add_argument('--seed', type=int, default=0)
ap.add_argument('--transform', default='log', choices=['log', 'clr', 'clrdet']); ap.add_argument('--refined'); ap.add_argument('--gate', type=float, default=0.1)
ap.add_argument('--renorm', action='store_true'); ap.add_argument('--shift', type=float, default=0.0); ap.add_argument('--exclude')
ap.add_argument('--root-only', action='store_true'); ap.add_argument('--balance-visits', action='store_true'); ap.add_argument('--drop-trip', type=int, choices=range(1,6))
ap.add_argument('--keep-km', action='store_true'); ap.add_argument('--published', action='store_true'); ap.add_argument('--denominators'); ap.add_argument('--pseudocount', type=float, default=1e-6)
a = ap.parse_args()
IN, OUT = a.IN, a.OUT; os.makedirs(OUT, exist_ok=True)
mags = pd.read_csv(f'{IN}/mag_index.tsv', sep='\t').mag_id.values
D = pd.read_csv(f'{IN}/design.tsv', sep='\t', low_memory=False); D = D[D.included.astype(str).str.lower().isin(['true', '1'])]
D = D[D.compartment.isin(['Surface', 'Deep', 'RootAdjacent'])].copy(); D['site'] = D.site.astype(int)
if a.refined:                                                     # stringent-mapping depth product, same samples and genomes
    gi = {m: i for i, m in enumerate(mags)}; X = np.zeros((len(D), len(mags)))
    for r, s in enumerate(D.sample_id.values):
        C = pd.read_csv(f'{a.refined}/coverage/{s}.tsv', sep='\t')
        C.columns = ['genome', 'mean', 'covfrac', 'tmean', 'reads', 'length']
        C = C[C.genome.isin(gi)]; v = np.where(C.covfrac.values >= a.gate, C['mean'].values, 0.0)
        X[r, [gi[g] for g in C.genome]] = v / max(v.sum(), 1e-30)
    D = D.reset_index(drop=True)
else:
    z = np.load(f'{IN}/sample_by_mag_coverm_relative_abundance.npz', allow_pickle=True)
    X = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape'])).toarray()
if a.batches:
    L = pd.read_csv(a.batches, sep='\t'); L = L[(L.assay == 'shotgun') & (~L.is_control.astype(bool))].drop_duplicates('library_id')
    L['ext'] = L.extraction_kit.fillna('not recorded'); L['lib'] = L.library_kit.fillna('not recorded'); L['run'] = L.run_number.astype('Int64').astype(str).replace('<NA>', 'unknown')
    D = D.merge(L[['library_id', 'ext', 'lib', 'run']], left_on='sample_id', right_on='library_id', how='left')
    D[['ext', 'lib', 'run']] = D[['ext', 'lib', 'run']].fillna('not recorded'); D['batch'] = D.ext + ' | ' + D.lib + ' | run ' + D.run
if not a.refined: X = X[D.sample_index.values]
D = D.reset_index(drop=True)
if a.drop_trip:
    keep = (D.trip != f'trip{a.drop_trip}').to_numpy(); X = X[keep]; D = D.loc[keep].reset_index(drop=True)
exfiles = [x for x in [f'{IN}/excluded_genomes.txt', a.exclude] if x and os.path.exists(x)]
excluded = {x.strip() for f in exfiles for x in open(f) if x.strip()}
soil_columns = ~np.isin(mags, list(excluded))
X[:, ~soil_columns] = 0
if a.renorm or a.refined: X = X / np.maximum(X.sum(1, keepdims=True), 1e-30)
ps = a.pseudocount; Lg = np.log10(X + ps)
if a.transform == 'clr': Lg = Lg - Lg[:, soil_columns].mean(1, keepdims=True)
elif a.transform == 'clrdet':
    det = X > 0; ref = (np.where(det, Lg, 0).sum(1) / np.maximum(det.sum(1), 1))[:, None]; Lg = Lg - ref
sites = np.array(sorted(D.site.unique()))
# ------------------------------------------------------------------ units: (site, visit, compartment) -> sample rows
units = {}
for (s, t, c), g in D.groupby(['site', 'trip', 'compartment']): units.setdefault(s, {}).setdefault(t, {})[c] = g
if a.within_batch and a.drop_unknown_kit:
    for s in units:
        for t in units[s]:
            for c in list(units[s][t]):
                g = units[s][t][c]; g = g[g.ext != 'not recorded']
                if len(g): units[s][t][c] = g
                else: del units[s][t][c]
def shared_batch(a_, b_):
    common = sorted(set(a_.batch) & set(b_.batch), key=lambda x: (-((a_.batch == x).sum() + (b_.batch == x).sum()), x))
    return common[0] if common else None
# visits dropped by the within-batch restriction, per contrast and site (for the thinning control)
def dropped(c1, c2):
    out = {}
    for s in units:
        n = 0
        for t, u in units[s].items():
            if c1 in u and c2 in u and shared_batch(u[c1], u[c2]) is None: n += 1
        out[s] = n
    return out
rng_thin = np.random.default_rng(500000 + (a.thin_batch or 0))
if a.block:
    rng = np.random.default_rng(700000 + 1000 * a.block + a.seed)
    km_site = D.groupby('site').transect_km.mean().reindex(sites).values; order = sites[np.argsort(km_site)]
    blocks = [order[i:i + a.block] for i in range(0, len(order), a.block)]
    draw = np.concatenate([blocks[i] for i in rng.integers(0, len(blocks), len(blocks))])
else: draw = sites
def pref(c1, c2):
    """Per-site preferences (list over drawn sites), number of visits per species and site."""
    drop = dropped(c1, c2) if a.thin_batch is not None else None
    cache = {}
    for s in np.unique(draw):
        vis = [t for t, u in units[s].items() if c1 in u and c2 in u]
        if drop is not None and drop[s]:
            vis = list(rng_thin.permutation(sorted(vis))[drop[s]:])
        d = []; m = []
        for t in sorted(vis):
            A, B = units[s][t][c1], units[s][t][c2]
            if a.within_batch:
                b = shared_batch(A, B)
                if b is None: continue
                A, B = A[A.batch == b], B[B.batch == b]
            ia, ib = A.index.values, B.index.values
            d.append(Lg[ia].mean(0) - Lg[ib].mean(0)); m.append((X[ia] > 0).any(0) | (X[ib] > 0).any(0))
        if not d: cache[s] = None; continue
        d = np.array(d); m = np.array(m); n = m.sum(0)
        cache[s] = (np.where(n > 0, (d * m).sum(0) / np.maximum(n, 1), np.nan), n)
    per = [cache[s] for s in draw if cache[s] is not None]
    P = np.array([p for p, _ in per]); V = np.array([n for _, n in per])
    with np.errstate(all='ignore'): mean = np.nanmean(P, 0)
    return mean + a.shift, np.isfinite(P).sum(0), V.sum(0), len(per)
out = pd.DataFrame({'mag': mags}); den = []
for c1, c2 in [('RootAdjacent', 'Surface'), ('RootAdjacent', 'Deep'), ('Deep', 'Surface')]:
    k = f'{c1[0]}{c2[0]}'; p, n, nv, nsite = pref(c1, c2)
    out[f'{k}_all'] = p; out[f'{k}_all_n'] = n
    den.append(pd.DataFrame({'mag': mags, 'variable': k, 'sites': n, 'visits': nv, 'sites_with_both_compartments': nsite}))
Q = pd.read_csv(f'{IN}/q4_species_pref.tsv', sep='\t').set_index('mag').reindex(mags)
if not (a.keep_km or a.published):
    from preference_helpers import transect_preference
    kd = D[D.compartment == 'RootAdjacent'] if a.root_only else D
    if a.drop_unknown_kit:
        kd = kd[kd.ext != 'not recorded']
    if a.within_batch:
        counts=kd.groupby('batch').size()
        chosen=sorted(counts.index, key=lambda x: (-counts[x], x))[0]
        kd=kd[kd.batch==chosen]
        print('transect batch',chosen,'libraries',len(kd),'sites',kd.site.nunique(),flush=True)
    # CLR is a signed log ratio. Exponentiate it to obtain positive geographic
    # weights; retain original detection and never create detections with a pseudocount.
    weights = X if a.transform == 'log' else np.where(X > 0, 10.0 ** Lg, 0.0)
    pos, nsites = transect_preference(weights, X > 0, kd, draw, a.balance_visits)
    out['km_all'] = pos; out['km_all_nsite'] = nsites
else:
    out['km_all'] = Q['km_all'].values; out['km_all_nsite'] = Q['km_all_nsite'].values
if a.denominators:                                               # visits at which the species was detected, per site-visit unit
    det_v = np.zeros(len(mags), int)
    for s in sites:
        for t, u in units[s].items():
            ix = np.concatenate([g.index.values for g in u.values()]); det_v += (X[ix] > 0).any(0)
    den.append(pd.DataFrame({'mag': mags, 'variable': 'km', 'sites': out['km_all_nsite'].values, 'visits': det_v, 'sites_with_both_compartments': np.nan}))
    pd.concat(den).to_csv(a.denominators, sep='\t', index=False)
if a.published:
    for k in ['RS', 'RD', 'DS']: out[f'{k}_all'] = Q[f'{k}_all'].values + a.shift; out[f'{k}_all_n'] = Q[f'{k}_all_n'].values
exfiles = [x for x in [f'{IN}/excluded_genomes.txt', a.exclude] if x and os.path.exists(x)]
if exfiles:
    ex = {x.strip() for f in exfiles for x in open(f) if x.strip()}; m = out.mag.isin(ex)
    for c in out:
        if c.startswith(('RS_','RD_','DS_','km_')): out.loc[m,c] = 0 if c.endswith(('_n','_nsite')) else np.nan
    print('preferences set to missing for', int(m.sum()), 'genomes')
out.to_csv(f'{OUT}/q4_species_pref.tsv', sep='\t', index=False, float_format='%.6g')
for f in ['og_by_species.tsv.gz', 'genome_traits.tsv', 'taxonomy_r232.tsv', 'bac120.tree', 'ar53.tree']:
    if not os.path.exists(f'{OUT}/{f}') and os.path.exists(f'{IN}/{f}'): os.symlink(os.path.realpath(f'{IN}/{f}'), f'{OUT}/{f}')
for k in ['RS', 'RD', 'DS', 'km']:
    x, y = out[f'{k}_all'].values, Q[f'{k}_all'].values; nn = out[f'{k}_all_n' if k != 'km' else 'km_all_nsite'].values
    ok = np.isfinite(x) & np.isfinite(y) & (nn >= 10) & (Q[f'{k}_all_n' if k != 'km' else 'km_all_nsite'].values >= 10)
    print(f'{k}: species with >=10 sites {int((np.isfinite(x) & (nn >= 10)).sum())}; r with published {np.corrcoef(x[ok], y[ok])[0, 1]:.4f} '
          f'(n {int(ok.sum())}), same sign {np.mean(np.sign(x[ok]) == np.sign(y[ok])):.3f}, max abs diff {np.abs(x[ok] - y[ok]).max():.3g}', flush=True)
