#!/usr/bin/env python3
"""Null distribution of the habitat tests when the habitat variable follows the phylogeny and is unrelated to gene
content. For each habitat variable, values are simulated by Brownian motion on the trees of the species genomes
(bacteria and archaea separately), mixed with independent noise (share of phylogenetic variance LAMBDA), given the
mean and standard deviation of the observed variable, and assigned to the species that have an observed value. The
screen (habitat_markers.py) and the tree test (tree_markers.py) are then run unchanged.
Usage: null_sim.py IN OUT SIM LAMBDA [--keep-markers]
IN holds the six inputs (og_by_species.tsv.gz, q4_species_pref.tsv, genome_traits.tsv, taxonomy_r232.tsv, bac120.tree,
ar53.tree) and the scripts habitat_markers.py and tree_markers.py. Seed of simulation SIM at share LAMBDA:
5000 + SIM + int(LAMBDA * 1000). Runs of the paper: SIM 1-30 at LAMBDA 0, 0.5 and 1 (results/null_summary.tsv);
2 Dec 2026: SIM 1-30 at LAMBDA 0.9 and 0.95 (results/nulls/). With --keep-markers, the families returned by
both tests (same variable and direction) are also written to OUT/.../markers.tsv (columns og, var) so that unique
families can be counted; without it the output is as before."""
import sys, os, subprocess, numpy as np, pandas as pd
from scipy.stats import norm
from Bio import Phylo
IN, OUT, SIM, LAM = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]); KEEP = '--keep-markers' in sys.argv[5:]
W = f'{OUT}/l{LAM:.2f}_s{SIM:03d}'; os.makedirs(f'{W}/in', exist_ok=True); sys.setrecursionlimit(100000)
P = pd.read_csv(f'{IN}/q4_species_pref.tsv', sep='\t'); rng = np.random.default_rng(5000 + SIM + int(LAM * 1000))
trees = [Phylo.read(f'{IN}/{t}', 'newick') for t in ('bac120.tree', 'ar53.tree')]
def bm(tree):
    v = {}
    def rec(cl, x):
        x = x + rng.normal(0, np.sqrt(max(cl.branch_length or 0.0, 0.0)))
        if cl.is_terminal(): v[cl.name] = x
        for c in cl.clades: rec(c, x)
    for c in tree.root.clades: rec(c, 0.0)
    return v
out = P.copy()
for col in ['RS_all', 'RD_all', 'DS_all', 'km_all']:
    v = {}
    for t in trees: v.update(bm(t))
    z = out.mag.map(v).to_numpy(float).copy(); miss = ~np.isfinite(z); z[miss] = rng.normal(np.nanmean(z), np.nanstd(z), miss.sum())
    z = (z - z.mean()) / z.std(); z = np.sqrt(LAM) * z + np.sqrt(1 - LAM) * rng.normal(0, 1, len(z))
    obs = P[col].to_numpy(float); ok = np.isfinite(obs)
    out[col] = np.where(ok, np.nanmean(obs) + np.nanstd(obs) * z, np.nan)
out.to_csv(f'{W}/in/q4_species_pref.tsv', sep='\t', index=False, float_format='%.6g')
for f in ['og_by_species.tsv.gz', 'genome_traits.tsv', 'taxonomy_r232.tsv']:
    if not os.path.exists(f'{W}/in/{f}'): os.symlink(os.path.abspath(f'{IN}/{f}'), f'{W}/in/{f}')
py = sys.executable
with open(f'{W}/main.log', 'w') as lg: subprocess.run([py, f'{IN}/habitat_markers.py', f'{W}/in', f'{W}/main', '--cov', 'completeness,contamination,size', '--cov-both', '--perm', '0', '--splits', '0'], stdout=lg, stderr=subprocess.STDOUT, check=True)
with open(f'{W}/tree.log', 'w') as lg: subprocess.run([py, f'{IN}/tree_markers.py', f'{W}/in', f'{IN}/bac120.tree', f'{IN}/ar53.tree', f'{W}/main.tsv.gz', f'{W}/tree'], stdout=lg, stderr=subprocess.STDOUT, check=True)
m = pd.read_csv(f'{W}/main.tsv.gz', sep='\t').set_index('og'); t = pd.read_csv(f'{W}/tree.tsv.gz', sep='\t', index_col=0).reindex(m.index); row = dict(sim=SIM, lam=LAM); kept = []
for k in ['RS', 'RD', 'DS', 'km']:
    a = (m['q_' + k] < .05); b = (t['q_' + k] < .05); row[f'screen_{k}'] = int(a.sum()); row[f'tree_{k}'] = int(b.sum()); row[f'both_{k}'] = int((a & b & (np.sign(m['t_' + k]) == np.sign(t['t_' + k]))).sum())
    if KEEP: kept += [(o, k) for o in m.index[a & b & (np.sign(m['t_' + k]) == np.sign(t['t_' + k]))]]
    row[f'screen_p05_{k}'] = float((2 * (1 - norm.cdf(np.abs(m['t_' + k].dropna()))) < .05).mean()); row[f'tree_p05_{k}'] = float((2 * (1 - norm.cdf(np.abs(t['t_' + k].dropna()))) < .05).mean())
pd.DataFrame([row]).to_csv(f'{W}/summary.tsv', sep='\t', index=False)
if KEEP: pd.DataFrame(kept, columns=['og', 'var']).to_csv(f'{W}/markers.tsv', sep='\t', index=False)
os.remove(f'{W}/main.tsv.gz'); os.remove(f'{W}/tree.tsv.gz'); print('done', SIM, LAM)
