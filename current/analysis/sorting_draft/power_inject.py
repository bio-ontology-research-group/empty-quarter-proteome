#!/usr/bin/env python3
"""Power of the within-species gene-content comparison (d1_presence.py): add a known difference to real data.
The site-by-gene matrix of differences in log2 relative coverage is rebuilt exactly as in d1_presence.py. For a
random set of genes per genome and contrast, a constant difference delta (log2 units; sign random) is added at every
site and the sign-flip test is repeated. Reported: share with P < 0.05, and share detected at BH q < 0.1 when 1% or
5% of the genes of the genome carry the difference (the other genes keep their observed P).
Usage: power_inject.py VIEW CODE OUT NPROC"""
import sys, os, warnings
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
VIEW, CODE, OUT, NP = Path(sys.argv[1]), sys.argv[2], Path(sys.argv[3]), int(sys.argv[4])
sys.path.insert(0, CODE)
from _common import CONTRASTS, bh_fdr, load_complete_genes, load_eq_samples, sign_flip_test_matrix
from d1_presence import _read_sample_rc
DELTAS = [0.25, 0.5, 0.585, 1.0, 1.585, 2.0, 3.0, 4.4]   # log2: 1.19x, 1.41x, 1.5x, 2x, 3x, 4x, 8x, gene absent in one compartment
FRACS = [0.01, 0.05]; NSUB = 400; NDRAW = 20
def site_matrix(eq, data, a, b):
    d = {}
    for (site, trip), g in eq.groupby(['site', 'trip'], sort=True):
        sa = g[g.compartment == a]['sample'].tolist(); sb = g[g.compartment == b]['sample'].tolist()
        if not sa or not sb: continue
        ya = np.mean([np.log2(data[s][1].astype(np.float64) + 0.05) for s in sa], axis=0)
        yb = np.mean([np.log2(data[s][1].astype(np.float64) + 0.05) for s in sb], axis=0)
        d.setdefault(site, []).append(ya - yb)
    sites = sorted(d)
    return (np.column_stack([np.mean(d[s], axis=0) for s in sites]) if sites else None), len(sites)
def one(args):
    k, genome, eq, data = args
    rng = np.random.default_rng(1000 + k); out = []
    eqs = eq[eq['sample'].isin(set(data))]
    for cname, a, b in CONTRASTS:
        M, ns = site_matrix(eqs, data, a, b)
        if M is None or ns < 6: continue
        seed = 42 + k * 1000
        p0 = sign_flip_test_matrix(M, max_exact_n=16, n_perm=20000, seed=seed)[6]
        sd = M.std(axis=1, ddof=1); m = len(p0)
        sub = rng.choice(m, size=min(NSUB, m), replace=False); sg = rng.choice([-1.0, 1.0], size=len(sub))
        row = dict(genome=genome, contrast=cname, n_sites=ns, n_genes=m, min_p_possible=(2.0 ** (1 - ns) if ns <= 16 else 1 / 20001),
                   median_sd=float(np.median(sd)), obs_p05=float((p0 < 0.05).mean()), obs_q10=int((bh_fdr(p0) < 0.1).sum()))
        fl = rng.choice([-1.0, 1.0], size=M.shape)
        row['null_p05'] = float((sign_flip_test_matrix(M * fl, max_exact_n=16, n_perm=20000, seed=seed)[6] < 0.05).mean())
        for dl in DELTAS:
            pi = sign_flip_test_matrix(M[sub] + (sg * dl)[:, None], max_exact_n=16, n_perm=20000, seed=seed)[6]
            row[f'p05_d{dl}'] = float((pi < 0.05).mean())
            for fr in FRACS:
                kk = max(1, int(round(fr * m))); det = []
                for _ in range(NDRAW):
                    j = rng.choice(len(sub), size=min(kk, len(sub)), replace=False); p = p0.copy(); p[sub[j]] = pi[j]
                    q = bh_fdr(p); det.append((q[sub[j]] < 0.1).mean())
                row[f'q10_f{fr}_d{dl}'] = float(np.mean(det))
        out.append(row)
    return out
if __name__ == '__main__':
    OUT.mkdir(parents=True, exist_ok=True)
    eq = load_eq_samples(VIEW); genes = load_complete_genes(VIEW, min_length=300)
    g2g = {str(g): d['gene'].to_numpy(dtype=str) for g, d in genes.groupby('genome', sort=True)}
    excluded = set((Path(__file__).parent / 'inputs/excluded_genomes.txt').read_text().split())
    g2g = {g: genes for g, genes in g2g.items() if g not in excluded}
    samples = sorted(eq['sample'].unique())
    with Pool(min(NP, 64)) as p: res = p.map(_read_sample_rc, [(s, VIEW, g2g) for s in samples])
    per = {g: {} for g in g2g}
    for s, gm in res:
        for g, v in gm.items(): per[g][s] = v
    tasks = [(k, g, eq, per[g]) for k, g in enumerate(sorted(g2g)) if per[g]]
    with Pool(NP) as p: rows = [r for rr in p.map(one, tasks, chunksize=1) for r in rr]
    T = pd.DataFrame(rows); T.to_csv(OUT / 'power_by_genome.tsv', sep='\t', index=False, float_format='%.5g')
    with open(OUT / 'power_summary.txt', 'w') as fo:
        fo.write(f'samples {len(samples)}; genome x contrast tests {len(T)}; genes x contrast {int(T.n_genes.sum())}\n')
        fo.write('Sites per test: ' + ', '.join(f'{int(n)} sites: {c} tests' for n, c in T.n_sites.value_counts().sort_index().items()) + '\n')
        fo.write(f'Median between-site SD of the difference (log2): {T.median_sd.median():.3f}\n')
        w = T.n_genes / T.n_genes.sum()
        fo.write('\nAll contrasts, weighted by genes. delta is log2 difference between compartments at every site.\n')
        fo.write('delta\tfold\tP<0.05\tq<0.1 if 1% of genes\tq<0.1 if 5% of genes\n')
        for dl in DELTAS:
            fo.write(f'{dl}\t{2**dl:.2f}\t{(T[f"p05_d{dl}"] * w).sum():.3f}\t{(T[f"q10_f0.01_d{dl}"] * w).sum():.3f}\t{(T[f"q10_f0.05_d{dl}"] * w).sum():.3f}\n')
        for c, g in T.groupby('contrast'):
            w = g.n_genes / g.n_genes.sum()
            fo.write(f'\n{c}: tests {len(g)}, median sites {g.n_sites.median():.0f}, observed P<0.05 {(g.obs_p05 * w).sum():.4f}, observed q<0.1 {int(g.obs_q10.sum())}\n')
            for dl in DELTAS:
                fo.write(f'  delta {dl}: P<0.05 {(g[f"p05_d{dl}"] * w).sum():.3f}; q<0.1 (1%) {(g[f"q10_f0.01_d{dl}"] * w).sum():.3f}; q<0.1 (5%) {(g[f"q10_f0.05_d{dl}"] * w).sum():.3f}\n')
        fo.write('\nBy number of sites (all contrasts): n_sites, tests, P<0.05 at 2-fold, q<0.1 (5% of genes) at 2-fold, at absent\n')
        for n, g in T.groupby('n_sites'):
            w = g.n_genes / g.n_genes.sum()
            fo.write(f'  {int(n)}\t{len(g)}\t{(g["p05_d1.0"] * w).sum():.3f}\t{(g["q10_f0.05_d1.0"] * w).sum():.3f}\t{(g["q10_f0.05_d4.4"] * w).sum():.3f}\n')
        fo.write('\nNominal rate when the sign of every site difference is randomised (no difference): by contrast, observed vs null\n')
        for c, g in T.groupby('contrast'):
            w = g.n_genes / g.n_genes.sum(); o = (g.obs_p05 * w).sum(); n0 = (g.null_p05 * w).sum()
            fo.write(f'  {c}: observed {o:.4f}, null {n0:.4f}')
            for dl in (0.585, 1.0, 2.0):
                pw = (g[f"p05_d{dl}"] * w).sum(); fo.write(f'; share of genes with a {2**dl:.1f}-fold difference that explains the excess {max(0, (o - n0) / (pw - n0)):.4f}')
            fo.write('\n')
        w = T.n_genes / T.n_genes.sum(); o = (T.obs_p05 * w).sum(); n0 = (T.null_p05 * w).sum()
        fo.write(f'  all: observed {o:.4f}, null {n0:.4f}; ' + '; '.join(f'{2**dl:.1f}-fold: {max(0, (o - n0) / ((T[f"p05_d{dl}"] * w).sum() - n0)):.4f}' for dl in (0.585, 1.0, 2.0)) + '\n')
        for lab, g in [('6 to 8 sites', T[T.n_sites <= 8]), ('9 sites', T[T.n_sites == 9]), ('10 or more sites', T[T.n_sites >= 10])]:
            w = g.n_genes / g.n_genes.sum()
            fo.write(f'\n{lab}: tests {len(g)}, genomes {g.genome.nunique()}, genes x contrast {int(g.n_genes.sum())}, observed q<0.1 {int(g.obs_q10.sum())}, observed P<0.05 {(g.obs_p05 * w).sum():.4f}, null {(g.null_p05 * w).sum():.4f}\n')
            for dl in DELTAS:
                e1 = (g[f"q10_f0.01_d{dl}"] * g.n_genes * 0.01).sum(); e5 = (g[f"q10_f0.05_d{dl}"] * g.n_genes * 0.05).sum()
                fo.write(f'  delta {dl} ({2**dl:.2f}-fold): P<0.05 {(g[f"p05_d{dl}"] * w).sum():.3f}; q<0.1 if 1% of genes {(g[f"q10_f0.01_d{dl}"] * w).sum():.3f} (expected discoveries {e1:.0f}); if 5% {(g[f"q10_f0.05_d{dl}"] * w).sum():.3f} (expected {e5:.0f})\n')
    print(open(OUT / 'power_summary.txt').read())
