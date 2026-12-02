#!/usr/bin/env python3
"""Detection limit of the within-species comparison of allele frequencies (d2_alleles.py).
The comparison is run unchanged; for every species and contrast, the matrix of site-level differences in
arcsine-square-root allele frequency that enters the sign-flip test is also used to (i) estimate the share of tests
with P < 0.05 when the sign of every site difference is random, and (ii) add a constant difference DELTA at every
site to 400 random positions and repeat the test. Reported per species and contrast: number of positions, sites,
observed and null share with P < 0.05, positions passing BH q < 0.1, share with P < 0.05 after the addition, and the
share passing BH q < 0.1 when 1% of the positions carry the difference.
Usage: power_alleles.py VIEW CODE OUT NPROC"""
import sys, os, numpy as np, pandas as pd
from pathlib import Path
VIEW, CODE, OUT, NP = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), int(sys.argv[4])
sys.path.insert(0, CODE)
import _common, d2_alleles
DELTAS = [0.05, 0.1, 0.2, 0.3, 0.5]      # arcsine-square-root units; 0.1 is a change from 50% to 60%
OUT.mkdir(parents=True, exist_ok=True); (OUT / 'parts').mkdir(exist_ok=True)
orig = _common.sign_flip_test_matrix; bh = _common.bh_fdr
def wrapped(M, max_exact_n=16, n_perm=20000, seed=42):
    res = orig(M, max_exact_n=max_exact_n, n_perm=n_perm, seed=seed); p0 = res[6]; m = len(p0)
    if m >= 50:
        rng = np.random.default_rng(seed + 17); ns = res[0]
        row = dict(seed=seed, n_pos=m, n_sites_median=float(np.median(ns)), n_sites_max=int(ns.max()), obs_p05=float(np.nanmean(p0 < .05)), obs_q10=int(np.nansum(bh(p0) < .1)))
        fl = rng.choice([-1.0, 1.0], size=M.shape); row['null_p05'] = float(np.nanmean(orig(M * fl, max_exact_n=max_exact_n, n_perm=n_perm, seed=seed)[6] < .05))
        sub = rng.choice(m, size=min(400, m), replace=False); sg = rng.choice([-1.0, 1.0], size=len(sub))
        for d in DELTAS:
            pi = orig(M[sub] + (sg * d)[:, None], max_exact_n=max_exact_n, n_perm=n_perm, seed=seed)[6]; row[f'p05_d{d}'] = float(np.nanmean(pi < .05))
            kk = max(1, int(round(0.01 * m))); det = []
            for _ in range(10):
                j = rng.choice(len(sub), size=min(kk, len(sub)), replace=False); p = p0.copy(); p[sub[j]] = pi[j]; det.append(float(np.mean(bh(p)[sub[j]] < .1)))
            row[f'q10_f0.01_d{d}'] = float(np.mean(det))
        pd.DataFrame([row]).to_csv(OUT / 'parts' / f'{os.getpid()}_{seed}_{m}_{int(rng.integers(1e9))}.tsv', sep='\t', index=False)
    return res
d2_alleles.sign_flip_test_matrix = wrapped
if __name__ == '__main__':
    d2_alleles.run_d2_alleles(VIEW, OUT / 'd2', nproc=NP, min_sites=6, seed=42)
    import glob
    T = pd.concat([pd.read_csv(f, sep='\t') for f in glob.glob(str(OUT / 'parts' / '*.tsv'))], ignore_index=True); T['genome_index'] = (T.seed - 42) // 1000
    T.to_csv(OUT / 'power_alleles_by_comparison.tsv', sep='\t', index=False, float_format='%.5g')
    w = T.n_pos / T.n_pos.sum(); o = (T.obs_p05 * w).sum(); n0 = (T.null_p05 * w).sum()
    with open(OUT / 'power_alleles_summary.txt', 'w') as fo:
        fo.write(f'comparisons {len(T)}; species {T.genome_index.nunique()}; positions tested {int(T.n_pos.sum())}; passing BH q<0.1 {int(T.obs_q10.sum())}\n')
        fo.write(f'share with P<0.05: observed {o:.4f}, with random signs {n0:.4f}\n')
        rng = np.random.default_rng(3); gs = T.genome_index.unique(); grp = {k: v for k, v in T.groupby('genome_index')}
        for d in DELTAS:
            pw = (T[f'p05_d{d}'] * w).sum(); est = (o - n0) / (pw - n0); bs = []
            for _ in range(2000):
                Z = pd.concat([grp[k] for k in rng.choice(gs, len(gs))]); ww = Z.n_pos / Z.n_pos.sum(); bs.append((((Z.obs_p05 - Z.null_p05) * ww).sum()) / (((Z[f'p05_d{d}'] - Z.null_p05) * ww).sum()))
            fo.write(f'delta {d}: P<0.05 for {pw:.3f} of positions; passing BH when 1% differ {(T[f"q10_f0.01_d{d}"] * w).sum():.3f}; share of positions with this difference that accounts for the excess {est:.4f} (95% over species {np.percentile(bs, 2.5):.4f} to {np.percentile(bs, 97.5):.4f})\n')
        for lab, g in [('6 to 8 sites', T[T.n_sites_max <= 8]), ('9 or more sites', T[T.n_sites_max >= 9])]:
            if len(g): ww = g.n_pos / g.n_pos.sum(); fo.write(f'{lab}: comparisons {len(g)}, positions {int(g.n_pos.sum())}, P<0.05 at delta 0.2: {(g["p05_d0.2"] * ww).sum():.3f}, passing BH when 1% differ: {(g["q10_f0.01_d0.2"] * ww).sum():.3f}\n')
    print(open(OUT / 'power_alleles_summary.txt').read())
