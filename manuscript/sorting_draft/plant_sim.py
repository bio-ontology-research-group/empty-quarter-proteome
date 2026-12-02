#!/usr/bin/env python3
"""Error rate and power of the habitat-marker rule when true associations are present.
For each habitat variable, a background value is simulated as in null_sim.py (Brownian motion on the genome trees mixed
with independent variation, share of phylogenetic variance LAMBDA). NPLANT protein families are then chosen at random
among families carried by 20 to 1,000 species, and each adds a fixed amount (0.25 or 0.5 standard deviations of the
background, random sign) to the value of the species that carry it. The screen and the tree test are run unchanged; the
tree test is run a second time with Pagel's lambda searched down to 0.05. A discovery is true when the family was
planted. Non-planted discoveries are split into families that share carriers with a planted family (Jaccard >= 0.3)
and unrelated families.
Usage: plant_sim.py IN OUT SIM LAMBDA [NPLANT=300]"""
import sys, os, gzip, subprocess, numpy as np, pandas as pd, scipy.sparse as sp
from Bio import Phylo
IN, OUT, SIM, LAM = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]); NP = int(sys.argv[5]) if len(sys.argv) > 5 else 300
W = f'{OUT}/n{NP}_l{LAM:.2f}_s{SIM:03d}'; os.makedirs(f'{W}/in', exist_ok=True); sys.setrecursionlimit(100000)
P = pd.read_csv(f'{IN}/q4_species_pref.tsv', sep='\t'); rng = np.random.default_rng(9000 + SIM + int(LAM * 1000))
trees = [Phylo.read(f'{IN}/{t}', 'newick') for t in ('bac120.tree', 'ar53.tree')]
mi = {m: i for i, m in enumerate(P.mag)}; rows, cols, ogs = [], [], []
for l in gzip.open(f'{IN}/og_by_species.tsv.gz', 'rt'):
    og, d, sps = l.rstrip('\n').split('\t'); s = [mi[x] for x in sps.split(',') if x in mi]
    if len(s) < 20: continue
    rows += s; cols += [len(ogs)] * len(s); ogs.append(og)
X = sp.csc_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(len(P), len(ogs))); ogi = {o: i for i, o in enumerate(ogs)}
def bm(tree):
    v = {}
    def rec(cl, x):
        x = x + rng.normal(0, np.sqrt(max(cl.branch_length or 0.0, 0.0)))
        if cl.is_terminal(): v[cl.name] = x
        for c in cl.clades: rec(c, x)
    for c in tree.root.clades: rec(c, 0.0)
    return v
out = P.copy(); planted = {}
for key, col in [('RS', 'RS_all'), ('RD', 'RD_all'), ('DS', 'DS_all'), ('km', 'km_all')]:
    v = {}
    for t in trees: v.update(bm(t))
    z = out.mag.map(v).to_numpy(float).copy(); miss = ~np.isfinite(z); z[miss] = rng.normal(np.nanmean(z), np.nanstd(z), miss.sum())
    z = (z - z.mean()) / z.std(); z = np.sqrt(LAM) * z + np.sqrt(1 - LAM) * rng.normal(0, 1, len(z))
    obs = P[col].to_numpy(float); ok = np.isfinite(obs)
    n = np.asarray(X[ok].sum(0)).ravel(); cand = np.where((n >= 20) & (n <= 1000))[0]
    pl = rng.choice(cand, NP, replace=False); eff = np.where(np.arange(NP) < NP // 2, 0.25, 0.5) * rng.choice([-1, 1], NP)
    sig = np.asarray(X[:, pl] @ eff).ravel(); z = z + sig; planted[key] = (pl, eff, ok, sig)
    z = (z - z[ok].mean()) / z[ok].std()
    out[col] = np.where(ok, np.nanmean(obs) + np.nanstd(obs) * z, np.nan)
out.to_csv(f'{W}/in/q4_species_pref.tsv', sep='\t', index=False, float_format='%.6g')
for f in ['og_by_species.tsv.gz', 'genome_traits.tsv', 'taxonomy_r232.tsv']:
    if not os.path.exists(f'{W}/in/{f}'): os.symlink(os.path.abspath(f'{IN}/{f}'), f'{W}/in/{f}')
py = sys.executable
with open(f'{W}/main.log', 'w') as lg: subprocess.run([py, f'{IN}/habitat_markers.py', f'{W}/in', f'{W}/main', '--cov', 'completeness,contamination,size', '--cov-both', '--perm', '0', '--splits', '0'], stdout=lg, stderr=subprocess.STDOUT, check=True)
for tag, grid in [('tree', '1.0,0.95,0.9,0.8,0.7,0.5,0.3'), ('tree0', '1.0,0.95,0.9,0.8,0.7,0.5,0.3,0.2,0.1,0.05')]:
    with open(f'{W}/{tag}.log', 'w') as lg: subprocess.run([py, f'{IN}/tree_markers.py', f'{W}/in', f'{IN}/bac120.tree', f'{IN}/ar53.tree', f'{W}/main.tsv.gz', f'{W}/{tag}'], stdout=lg, stderr=subprocess.STDOUT, check=True, env=dict(os.environ, TREE_LAMBDAS=grid))
m = pd.read_csv(f'{W}/main.tsv.gz', sep='\t').set_index('og'); T = {k: pd.read_csv(f'{W}/{k}.tsv.gz', sep='\t', index_col=0).reindex(m.index) for k in ('tree', 'tree0')}
res = []
for key in ['RS', 'RD', 'DS', 'km']:
    pl, eff, ok, sig = planted[key]; pln = [ogs[i] for i in pl]; isp = pd.Series(m.index.isin(pln), index=m.index); tested = m['t_' + key].notna()
    es = pd.Series(np.abs(eff), index=pln).reindex(m.index); truesign = pd.Series(np.sign(eff), index=pln).reindex(m.index)
    Xo = X[ok]; Xp = Xo[:, pl]; npl = np.asarray(Xp.sum(0)).ravel(); so = sig[ok] - sig[ok].mean()
    def rsig(names):                                   # correlation of family presence with the summed planted signal
        Xn = Xo[:, [ogi[o] for o in names]]; n = Xo.shape[0]; sx = np.asarray(Xn.sum(0)).ravel(); cov = np.asarray(Xn.T @ so).ravel()
        return np.abs(cov / np.sqrt(np.maximum(sx * (1 - sx / n), 1e-9) * (so @ so)))
    bg = [o for o in m.index[tested.to_numpy() & ~isp.to_numpy()]]; bg = list(rng.choice(bg, min(3000, len(bg)), replace=False)); q99 = float(np.quantile(rsig(bg), 0.99)) if so @ so > 0 else np.inf
    calls = {'screen': (m['q_' + key] < .05)}
    for tag in ('tree', 'tree0'):
        b = (T[tag]['q_' + key] < .05); calls[tag] = b; calls['both' + tag[4:]] = calls['screen'] & b & (np.sign(m['t_' + key]) == np.sign(T[tag]['t_' + key]))
    for rule, c in calls.items():
        c = c.fillna(False) & tested; d = c[c].index; fp = [o for o in d if not isp[o]]
        rel = 0; linked = 0
        if fp:
            Xf = Xo[:, [ogi[o] for o in fp]]; inter = (Xf.T @ Xp).toarray(); nf = np.asarray(Xf.sum(0)).ravel()
            jac = inter / (nf[:, None] + npl[None, :] - inter); rel = int((jac.max(1) >= 0.3).sum()); linked = int((rsig(fp) > q99).sum())
        row = dict(sim=SIM, lam=LAM, var=key, rule=rule, planted_tested=int((isp & tested).sum()), discoveries=len(d), true=int((c & isp).sum()),
                   wrong_sign=int((c & isp & (np.sign(m['t_' + key]) != truesign)).sum()), false=len(fp), false_related=rel, false_unrelated=len(fp) - rel, false_linked=linked, nplant=NP)
        for e in (0.25, 0.5): row[f'power_{e}'] = float((c & isp & (es == e)).sum() / max(int((isp & tested & (es == e)).sum()), 1))
        res.append(row)
pd.DataFrame(res).to_csv(f'{W}/summary.tsv', sep='\t', index=False)
for f in ('main', 'tree', 'tree0'): os.remove(f'{W}/{f}.tsv.gz')
print('done', SIM, LAM)
