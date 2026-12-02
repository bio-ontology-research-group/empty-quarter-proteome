#!/usr/bin/env python3
"""Gene-side null of the habitat marker rule: protein families simulated on the species trees, unrelated to habitat,
tested against the OBSERVED habitat preferences with the unchanged screen (habitat_markers.py) and tree test
(tree_markers.py).

Model. Each simulated family copies the carrier numbers of a real family drawn at random (with replacement) from the
families present in at least 20 species: its number of carriers among the bacterial tree tips, among the archaeal tree
tips and among the species genomes in neither tree. A liability evolves by Brownian motion along each tree (bacteria
and archaea separately, independent), is standardised over the tips, and is mixed with independent normal noise so
that a share H2 of its variance is phylogenetic: z = sqrt(H2) * bm + sqrt(1 - H2) * noise. The k tips with the highest
liability carry the family (threshold model with the threshold set by the real carrier number). Carriers outside the
trees are drawn at random. The habitat preferences, covariates and taxonomy are the real ones.

Number of tests. By default as many families are simulated as there are real families in at least 20 species
(125,798), so that the screen's filter (family varies within at least three taxonomic families) acts as on the real
data. Because simulated families are spread more evenly over the tree than real ones, more of them pass that filter.
Two counts are therefore reported per habitat variable: (i) Benjamini-Hochberg over all simulated families tested;
(ii) 'matched': a random subset of the simulated families tested, of the same size as the real number tested by the
screen for that variable (74,143 / 77,242 / 68,679 / 86,560), with BH recomputed from the t statistics over that
subset for the screen and over its tree-tested part for the tree test. (ii) is the number to compare with the observed
269 / 414 / 263 / 507 marker rows; no linear scaling is involved.

Usage: gene_null_sim.py IN WORK H2 RUN [--nfam N] [--code DIR] [--keep]
  IN    directory with og_by_species.tsv.gz, q4_species_pref.tsv, genome_traits.tsv, taxonomy_r232.tsv, bac120.tree, ar53.tree
  WORK  output directory; the run writes WORK/h{H2}_r{RUN}/summary.tsv (one row per habitat variable) and markers.tsv
  --code directory holding habitat_markers.py and tree_markers.py (default: the directory of this script)
  --keep keep the simulated family table and the per-family test tables (deleted by default)
Seeds: simulation numpy default_rng(9000 + RUN + round(1000 * H2)); subset for the matched count default_rng(that + 100000).
Commands used (2 Dec 2026, Shaheen III, 50 runs per setting):
  python3 gene_null_sim.py <in> <work> 1.0 <run>     (and 0.9, 0.8; RUN = 1..50)
The matched counts use the t statistics as written by the two scripts (4 significant digits); recomputing the screen's
calls from them differs from the script's own count by a few families at most (column screen_from_t).
The tree test is run with TREE_LAMBDAS=1.0,0.95,0.9; this grid contains the maximum-likelihood lambda of every observed
habitat variable on the full default grid (1.0, 1.0, 0.95, 0.9), and the habitat data are the real ones, so the chosen
lambda is the same as in the paper (checked in each run's log)."""
import sys, os, gzip, argparse, subprocess, re, numpy as np, pandas as pd
from scipy.stats import t as tdist
from Bio import Phylo

ap = argparse.ArgumentParser(); ap.add_argument('IN'); ap.add_argument('WORK'); ap.add_argument('H2', type=float); ap.add_argument('RUN', type=int)
ap.add_argument('--nfam', type=int, default=0); ap.add_argument('--code', default=os.path.dirname(os.path.abspath(__file__))); ap.add_argument('--keep', action='store_true')
a = ap.parse_args(); sys.setrecursionlimit(100000)
SEED = 9000 + a.RUN + int(round(1000 * a.H2)); rng = np.random.default_rng(SEED)
W = f'{a.WORK}/h{a.H2:.2f}_r{a.RUN:03d}'; os.makedirs(f'{W}/in', exist_ok=True)
REAL_TESTED = {'RS': 74143, 'RD': 77242, 'DS': 68679, 'km': 86560}
OBS = {'RS': 269, 'RD': 414, 'DS': 263, 'km': 507}

T = pd.read_csv(f'{a.IN}/genome_traits.tsv', sep='\t', low_memory=False); mags = T['mag'].tolist(); mset = set(mags)
trees = [Phylo.read(f'{a.IN}/{t}', 'newick') for t in ('bac120.tree', 'ar53.tree')]
tips = [[x.name for x in tr.get_terminals() if x.name in mset] for tr in trees]
tipset = [set(x) for x in tips]; other = np.array(sorted(mset - tipset[0] - tipset[1]))
# real carrier numbers: per real family (>= 20 species, as in habitat_markers.py) carriers in bacteria, archaea, neither
K = []
for l in gzip.open(f'{a.IN}/og_by_species.tsv.gz', 'rt'):
    s = [x for x in l.rstrip('\n').split('\t')[2].split(',') if x in mset]
    if len(s) < 20: continue
    K.append((sum(x in tipset[0] for x in s), sum(x in tipset[1] for x in s), sum(x not in tipset[0] and x not in tipset[1] for x in s)))
K = np.array(K); NF = a.nfam or len(K)
pick = K[rng.integers(0, len(K), NF)]

def liability(tree, names, nf):
    """Brownian liability for nf families at the tips `names`, standardised per family, mixed with noise (share H2)."""
    idx = {n: i for i, n in enumerate(names)}; L = np.zeros((len(names), nf), dtype=np.float32)
    stack = [(c, np.zeros(nf, dtype=np.float32)) for c in tree.root.clades]
    while stack:
        cl, x = stack.pop()
        x = x + rng.normal(0, np.sqrt(max(cl.branch_length or 0.0, 0.0)), nf).astype(np.float32)
        if cl.is_terminal():
            if cl.name in idx: L[idx[cl.name]] = x
        else: stack.extend((c, x) for c in cl.clades)
    L = (L - L.mean(0)) / np.maximum(L.std(0), 1e-12)
    if a.H2 < 1: L = np.sqrt(a.H2) * L + np.sqrt(1 - a.H2) * rng.normal(0, 1, L.shape).astype(np.float32)
    return L

carriers = [[] for _ in range(NF)]; CH = 8192
for d in (0, 1):
    names = np.array(tips[d])
    for c0 in range(0, NF, CH):
        c1 = min(NF, c0 + CH); L = liability(trees[d], tips[d], c1 - c0)
        for j in range(c0, c1):
            k = int(min(pick[j, d], len(names)))
            if k: carriers[j].extend(names[np.argpartition(-L[:, j - c0], k - 1)[:k]])
for j in range(NF):
    k = int(min(pick[j, 2], len(other)))
    if k: carriers[j].extend(rng.choice(other, k, replace=False))
with gzip.open(f'{W}/in/og_by_species.tsv.gz', 'wt') as f:
    for j in range(NF): f.write(f'sim{j}\t0\t' + ','.join(carriers[j]) + '\n')
for fn in ['genome_traits.tsv', 'taxonomy_r232.tsv', 'q4_species_pref.tsv']:
    if not os.path.exists(f'{W}/in/{fn}'): os.symlink(os.path.realpath(f'{a.IN}/{fn}'), f'{W}/in/{fn}')
del carriers
py = sys.executable; env = dict(os.environ, TREE_LAMBDAS='1.0,0.95,0.9')
with open(f'{W}/main.log', 'w') as lg:
    subprocess.run([py, f'{a.code}/habitat_markers.py', f'{W}/in', f'{W}/main', '--cov', 'completeness,contamination,size', '--cov-both', '--perm', '0', '--splits', '0'], stdout=lg, stderr=subprocess.STDOUT, check=True)
with open(f'{W}/tree.log', 'w') as lg:
    subprocess.run([py, f'{a.code}/tree_markers.py', f'{W}/in', f'{a.IN}/bac120.tree', f'{a.IN}/ar53.tree', f'{W}/main.tsv.gz', f'{W}/tree'], stdout=lg, stderr=subprocess.STDOUT, check=True, env=env)

def bh(p):
    o = np.argsort(p); q = np.empty(len(p)); q[o] = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]; return np.minimum(q, 1)
mlog = open(f'{W}/main.log').read(); tlog = open(f'{W}/tree.log').read()
sdf = [int(s) - int(g) - 3 - 1 for s, g in re.findall(r'species (\d+), strata (\d+)', mlog)]
tinfo = re.findall(r'contrasts (\d+), lambda ([\d.]+)', tlog); tdf = [int(c) - 3 - 1 for c, _ in tinfo]
m = pd.read_csv(f'{W}/main.tsv.gz', sep='\t').set_index('og'); t = pd.read_csv(f'{W}/tree.tsv.gz', sep='\t', index_col=0).reindex(m.index)
rng2 = np.random.default_rng(SEED + 100000); rows = []; kept = []
for i, k in enumerate(['RS', 'RD', 'DS', 'km']):
    ts, tt = m['t_' + k].to_numpy(), t['t_' + k].to_numpy(); same = np.sign(ts) == np.sign(tt)
    a_ = (m['q_' + k] < .05).to_numpy(); b_ = (t['q_' + k] < .05).to_numpy(); both = a_ & b_ & same
    tested = np.where(np.isfinite(ts))[0]
    # check: q recomputed from t reproduces the scripts' calls
    # check: q recomputed from the stored t (4 significant digits) against the scripts' own calls (screen_from_t)
    screen_from_t = int((bh(2 * tdist.sf(np.abs(ts[tested]), sdf[i])) < .05).sum())
    n_match = min(REAL_TESTED[k], len(tested)); sub = np.sort(rng2.choice(tested, n_match, replace=False))
    qs = bh(2 * tdist.sf(np.abs(ts[sub]), sdf[i])); sub_t = sub[np.isfinite(tt[sub])]; qt = bh(2 * tdist.sf(np.abs(tt[sub_t]), tdf[i]))
    sa = np.zeros(len(ts), bool); sa[sub[qs < .05]] = True; sb = np.zeros(len(ts), bool); sb[sub_t[qt < .05]] = True; mboth = sa & sb & same
    rows.append(dict(h2=a.H2, run=a.RUN, seed=SEED, var=k, nfam=NF, lam=float(tinfo[i][1]), tested_screen=len(tested), tested_tree=int(np.isfinite(tt).sum()),
                     screen=int(a_.sum()), screen_from_t=screen_from_t, tree=int(b_.sum()), both=int(both.sum()),
                     matched_tested=n_match, matched_tested_tree=len(sub_t), matched_screen=int(sa.sum()), matched_tree=int(sb.sum()), matched_both=int(mboth.sum()), observed_both=OBS[k]))
    kept += [(o, k, 'all') for o in m.index[both]] + [(o, k, 'matched') for o in m.index[mboth]]
pd.DataFrame(rows).to_csv(f'{W}/summary.tsv', sep='\t', index=False)
pd.DataFrame(kept, columns=['og', 'var', 'bh']).to_csv(f'{W}/markers.tsv', sep='\t', index=False)
if not a.keep:
    for f in ('main.tsv.gz', 'tree.tsv.gz', 'in/og_by_species.tsv.gz'): os.remove(f'{W}/{f}')
print('done', a.H2, a.RUN, flush=True)
