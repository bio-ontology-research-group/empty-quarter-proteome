#!/usr/bin/env python3
"""Benchmark of the robust permutration test (Tran, Kananen and Bradley 2026; robust_permutration.py) against the
screen, the tree test and the two-test rule on the planted-signal simulations of plant_sim.py.
The simulated habitat values are regenerated with the code and random seeds of plant_sim.py, so that simulation SIM
with share LAMBDA and NPLANT planted families is the same data set as in plant_sim.py (NPLANT = 0 gives simulations
without planted families). The screen (habitat_markers.py) and the tree test (tree_markers.py, default lambda grid)
are rerun, and the robust permutration test is run twice: with per-species standard errors from site resampling
extending the tips (Tran et al.), and with adaptive shrinkage before it (Phylogenize2 default; compartment contrasts
only). Rules: screen, tree, both (screen and tree, same sign), rp, rpash, rp_screen and rpash_screen (rp and screen,
same sign), rp_both (all three).
Usage: rp_plant_sim.py IN SE_TSV OUT SIM LAMBDA NPLANT WORKERS"""
import sys, os, gzip, subprocess, numpy as np, pandas as pd, scipy.sparse as sp
from Bio import Phylo
sys.path.insert(0, '/scratch/project/k10018/work/extensions-20261205/proteome/upstream')
import robust_permutration as rpm
IN, SE, OUT, SIM, LAM, NP, WK = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
W = f'{OUT}/n{NP}_l{LAM:.2f}_s{SIM:03d}'; os.makedirs(f'{W}/in', exist_ok=True); sys.setrecursionlimit(1000000)
# ---- identical to plant_sim.py up to the written preferences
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
pd.DataFrame([{'variable':k,'family':ogs[i],'effect':float(e)} for k,(pl,eff,ok,sig) in planted.items() for i,e in zip(pl,eff)]).to_csv(f'{W}/truth.tsv',sep='\t',index=False)
# ---- tests
for f in ['og_by_species.tsv.gz', 'genome_traits.tsv', 'taxonomy_r232.tsv', 'bac120.tree', 'ar53.tree']:
    if not os.path.exists(f'{W}/in/{f}'): os.symlink(os.path.abspath(f'{IN}/{f}'), f'{W}/in/{f}')
py = sys.executable; env = dict(os.environ, OMP_NUM_THREADS='4', OPENBLAS_NUM_THREADS='4', MKL_NUM_THREADS='4')
if not os.path.exists(f'{W}/main.tsv.gz'):
    with open(f'{W}/main.log', 'w') as lg: subprocess.run([py, '/scratch/project/k10018/work/extensions-20261205/proteome/upstream/habitat_markers.py', f'{W}/in', f'{W}/main', '--cov', 'completeness,contamination,size', '--cov-both', '--perm', '0', '--splits', '0'], stdout=lg, stderr=subprocess.STDOUT, check=True, env=env)
if not os.path.exists(f'{W}/tree.tsv.gz'):
    with open(f'{W}/tree.log', 'w') as lg: subprocess.run([py, '/scratch/project/k10018/work/extensions-20261205/proteome/upstream/tree_markers.py', f'{W}/in', f'{IN}/bac120.tree', f'{IN}/ar53.tree', f'{W}/main.tsv.gz', f'{W}/tree'], stdout=lg, stderr=subprocess.STDOUT, check=True, env=env)
if os.environ.get('RP_ONLY_TESTS'): print('tests done', SIM, LAM, NP); sys.exit(0)
Tt, Pp, Xr, ogs2, mi2, phylos = rpm.load_inputs(f'{W}/in'); assert ogs2 == ogs
S = pd.read_csv(SE, sep='\t').set_index('mag'); lg = open(f'{W}/rp.log', 'w')
log = lambda m: (lg.write(m + '\n'), lg.flush())
RP = {}
for tag, ash in (('rp', False), ('rpash', True)):
    if os.path.exists(f'{W}/{tag}.tsv.gz'): RP[tag] = pd.read_csv(f'{W}/{tag}.tsv.gz', sep='\t', index_col=0); continue
    r2 = np.random.default_rng(31 + SIM); parts = []
    for key in ['RS', 'RD', 'DS', 'km']:
        r, _ = rpm.run_variable(key, Pp, Tt, Xr, ogs, mi2, phylos, S[f'se_{key}'].to_dict(), ash, 1000, WK, r2, log); parts.append(r)
    RP[tag] = pd.concat(parts, axis=1); RP[tag].to_csv(f'{W}/{tag}.tsv.gz', sep='\t', float_format='%.4g')
m = pd.read_csv(f'{W}/main.tsv.gz', sep='\t').set_index('og'); T = pd.read_csv(f'{W}/tree.tsv.gz', sep='\t', index_col=0).reindex(m.index)
RP = {k: v.reindex(m.index) for k, v in RP.items()}
res = []; rng2 = np.random.default_rng(77 + SIM)
for key in ['RS', 'RD', 'DS', 'km']:
    pl, eff, ok, sig = planted[key]; pln = [ogs[i] for i in pl]; isp = pd.Series(m.index.isin(pln), index=m.index); tested = m['t_' + key].notna()
    es = pd.Series(np.abs(eff), index=pln).reindex(m.index); truesign = pd.Series(np.sign(eff), index=pln).reindex(m.index)
    Xo = X[ok]; Xp = Xo[:, pl]; npl = np.asarray(Xp.sum(0)).ravel()
    sc = (m['q_' + key] < .05); tr = (T['q_' + key] < .05) & (np.sign(T['t_' + key]) == np.sign(m['t_' + key]))
    calls = {'screen': sc, 'tree': (T['q_' + key] < .05), 'both': sc & tr}
    for tag in ('rp', 'rpash'):
        q = RP[tag]['q_' + key]; t = RP[tag]['t_' + key]; c = q < .05
        calls[tag] = c; calls[tag + '_screen'] = c & sc & (np.sign(t) == np.sign(m['t_' + key])); calls[tag + '_both'] = calls[tag + '_screen'] & tr
    for rule, c in calls.items():
        c = c.fillna(False) & tested; d = c[c].index; fp = [o for o in d if not isp[o]]; rel = 0
        if fp and NP:
            Xf = Xo[:, [ogi[o] for o in fp]]; inter = (Xf.T @ Xp).toarray(); nf = np.asarray(Xf.sum(0)).ravel()
            jac = inter / (nf[:, None] + npl[None, :] - inter); rel = int((jac.max(1) >= 0.3).sum())
        tcol = T['t_' + key] if rule == 'tree' else (RP[rule]['t_' + key] if rule in RP else m['t_' + key])
        row = dict(sim=SIM, lam=LAM, var=key, rule=rule, nplant=NP, planted_tested=int((isp & tested).sum()), discoveries=len(d), true=int((c & isp).sum()),
                   wrong_sign=int((c & isp & (np.sign(tcol) != truesign)).sum()), false=len(fp), false_related=rel)
        for e in (0.25, 0.5): row[f'power_{e}'] = float((c & isp & (es == e)).sum() / max(int((isp & tested & (es == e)).sum()), 1))
        res.append(row)
pd.DataFrame(res).to_csv(f'{W}/summary.tsv', sep='\t', index=False)
# Retain discovery identities for the new conditional benchmark.
print('done', SIM, LAM, NP)
