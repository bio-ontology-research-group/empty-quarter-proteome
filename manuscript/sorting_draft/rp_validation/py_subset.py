#!/usr/bin/env python3
"""Run the Python robust permutration test (robust_permutration.py, or robust_permutration_fixed.py) on a subset of
families, either on the two trees as in the paper or on one tree (the joined tree written by prep_subset.py, which is
what the released R code takes). Null phenotypes depend only on the tree, the phenotype and the seed, not on the
families, so with the two trees and seed 17 this reproduces the published values (rp_real.tsv.gz) for the subset.

Usage (as run on 2 December 2026, on one 192-core node):
  py_subset.py CODE_DIR MODULE IN SE_TSV SUBSET_TSV OUT [--tree JOINED_TREE] [--seed 17] [--workers 180]
  CODE_DIR  folder holding MODULE.py (robust_permutration or robust_permutration_fixed)
  IN        q4_species_pref.tsv, genome_traits.tsv, og_by_species.tsv.gz, bac120.tree, ar53.tree, taxonomy_r232.tsv
  --tree    use this single tree instead of bac120.tree and ar53.tree
No adaptive shrinkage (the setting of the published markers), 1,000 null phenotypes, early stopping a=10, p=0.1.
Output OUT: one row per family, columns t_<VAR>, p_<VAR>, nnull_<VAR> (q is not meaningful on a subset)."""
import sys, argparse, importlib, numpy as np, pandas as pd

ap = argparse.ArgumentParser()
for a in ('code', 'module', 'IN', 'se', 'subset', 'out'): ap.add_argument(a)
ap.add_argument('--tree'); ap.add_argument('--seed', type=int, default=17); ap.add_argument('--workers', type=int, default=1)
ap.add_argument('--vars', default='RS,RD,DS,km')
a = ap.parse_args()
sys.path.insert(0, a.code); rpm = importlib.import_module(a.module)
T, P, X, ogs, mi, phylos = rpm.load_inputs(a.IN)
if a.tree:
    from Bio import Phylo
    phylos = [Phylo.read(a.tree, 'newick')]
keep = set(pd.read_csv(a.subset, sep='\t').og)
cols = [i for i, o in enumerate(ogs) if o in keep]; X = X.tocsc()[:, cols].tocsr(); ogs = [ogs[i] for i in cols]
print(f'{len(ogs)} families, trees {len(phylos)}, seed {a.seed}', flush=True)
S = pd.read_csv(a.se, sep='\t').set_index('mag'); rng = np.random.default_rng(a.seed); res = []
for key in a.vars.split(','):
    r, i = rpm.run_variable(key, P, T, X, ogs, mi, phylos, S[f'se_{key}'].to_dict(), False, 1000, a.workers, rng, lambda m: print(m, flush=True))
    res.append(r.drop(columns=[f'q_{key}'])); print(i, flush=True)
pd.concat(res, axis=1).to_csv(a.out, sep='\t', float_format='%.6g')
