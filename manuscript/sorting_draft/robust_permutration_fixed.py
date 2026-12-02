#!/usr/bin/env python3
"""Robust permutration test of Tran, Kananen and Bradley (2026, bioRxiv 10.64898/2026.07.15.738679), as used by
Phylogenize2 (core_method "permutrate-rlm"), reimplemented in Python for the habitat variables of the species genomes.
The implementation follows the released R code (github.com/pbradleylab/repermulize, R/repermulize.R, functions
add_uncertainty_to_tree, permutrate, repermulize_test, normal_estimate_pval; phylogenize ash_wrapper):

 1. Optional adaptive shrinkage of the phenotype (ashr, half-uniform mixture with a point mass at zero, null-biased
    prior with null weight 10), giving a posterior mean and standard deviation per species (Phylogenize2 default).
 2. Tip branches of the tree are extended by scale * (mix + (1 - mix) * sd_i / mean(sd)); scale and mix are chosen by
    Nelder-Mead on the AIC of a Brownian-motion model of the phenotype (start log10 scale 0, logit mix 0).
 3. Phylogenetically independent contrasts (PICs) of the phenotype and of the presence of each family on the extended
    tree. The statistic is the t value of a robust M-estimator (MASS::rlm, Huber psi, k = 1.345, MAD scale) of the
    phenotype PICs on the family PICs through the origin.
 4. Null phenotypes by "permutration": ancestral states by PICs, per-branch rates (change / sqrt(branch length)),
    branches binned into 10 quantile bins of the depth of the parent node, rates permuted within bins, new traits
    rebuilt from the root. 1,000 null phenotypes; the same t statistic is computed for each.
 5. Early stopping (a = 10, p = 0.1) and a two-sided p value from a normal approximation of the null statistics,
    then Benjamini-Hochberg within each habitat variable.
The bacterial and archaeal trees are handled as two trees: one common tip extension (scale, mix) is fitted to both,
null phenotypes are generated on each tree, and the contrasts of both trees are pooled in the regression.
Zero-length internal branches (< 1e-6) are collapsed before the analysis (they would give infinite rates). The
log10 scale of the tip extension is bounded to [-8, 8] (a phenotype without phylogenetic signal otherwise drives it
to overflow; at the bound the tree is a star).

Usage: robust_permutration.py IN OUT_PREFIX [--se SE_TSV] [--ashr] [--vars RS,RD,DS,km] [--workers N] [--seed S]
IN holds q4_species_pref.tsv, genome_traits.tsv, og_by_species.tsv.gz, bac120.tree, ar53.tree (and taxonomy_r232.tsv).

robust_permutration_fixed.py differs from robust_permutration.py in one place (load_inputs): a species that is a tip
of both trees is kept only in the tree of its GTDB domain instead of being counted twice (2 Dec 2026).
SE_TSV: per-species standard error of each habitat variable (columns mag, se_RS, se_RD, se_DS, se_km)."""
import sys, os, gzip, argparse, time, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import norm
from scipy.optimize import minimize

HUBER_K = 1.345


# ---------------------------------------------------------------- trees
class Tree:
    """Pruned tree as arrays. Nodes are numbered in postorder; tips carry names."""
    def __init__(self, phylo, keep, collapse=1e-6):
        sys.setrecursionlimit(1000000)
        par, bl, name, kids = [], [], [], []
        def rec(cl):
            b = max(cl.branch_length or 0.0, 0.0)
            if cl.is_terminal():
                if cl.name not in keep: return None
                i = len(par); par.append(-1); bl.append(b); name.append(cl.name); kids.append([]); return (i, b)
            ch = [x for x in (rec(c) for c in cl.clades) if x is not None]
            if not ch: return None
            if len(ch) == 1:                                    # unary node: merge with its single child
                i, cb = ch[0]; bl[i] = cb + b; return (i, cb + b)
            cc = []
            for i, cb in ch:                                    # collapse zero-length internal children
                if kids[i] and bl[i] < collapse: cc += kids[i]
                else: cc.append(i)
            j = len(par); par.append(-1); bl.append(b); name.append(None); kids.append(cc)
            for i in cc: par[i] = j
            return (j, b)
        r, _ = rec(phylo.root)
        self.root = r; self.par = np.array(par); self.bl = np.array(bl, float); self.bl[r] = 0.0
        self.kids = kids; self.name = name
        alive = np.zeros(len(par), bool); st = [r]
        while st:
            x = st.pop(); alive[x] = True; st += kids[x]
        self.post = [i for i in range(len(par)) if alive[i]]        # children are created before parents
        self.tips = [i for i in self.post if not kids[i]]; self.tipnames = [name[i] for i in self.tips]
        self.tipidx = {t: k for k, t in enumerate(self.tips)}
        self.internal = [i for i in self.post if kids[i]]; self.intidx = {t: k for k, t in enumerate(self.internal)}
        self.edges = [i for i in self.post if i != r]                # an edge is identified by its child node

    def lengths(self, ext=None):
        b = self.bl.copy()
        if ext is not None: b[self.tips] += ext
        return b

    def pic(self, V, ext=None, want_asr=False):
        """PICs of the columns of V (n_tips x m), Felsenstein's algorithm; multifurcations resolved by sequential
        pairing (zero-length branches). Returns normalised contrasts (k x m), their variances, root extra length and,
        optionally, the ancestral (subtree) estimates of the internal nodes (n_int x m)."""
        b = self.lengths(ext); V = np.asarray(V, float)
        val = {}; C = []; cv = []; A = np.zeros((len(self.internal), V.shape[1])) if want_asr else None
        for i in self.post:
            if not self.kids[i]:
                val[i] = (V[self.tipidx[i]], 0.0); continue
            it = [(val[c][0], b[c] + val[c][1]) for c in self.kids[i]]
            for c in self.kids[i]: del val[c]
            x, v = it[0]
            for x2, v2 in it[1:]:
                v = max(v, 1e-12); v2 = max(v2, 1e-12)
                C.append((x - x2) / np.sqrt(v + v2)); cv.append(v + v2)
                x = (x / v + x2 / v2) / (1 / v + 1 / v2); v = v * v2 / (v + v2)
            val[i] = (x, v)
            if want_asr: A[self.intidx[i]] = x
        return np.array(C), np.array(cv), val[self.root][1], A

    def loglik_parts(self, y, ext):
        """Pieces of the ML log-likelihood of Brownian motion with a free root value: sum u^2, sum log v, log v0, n."""
        u, cv, v0, _ = self.pic(y[:, None], ext)
        return float((u ** 2).sum()), float(np.log(cv).sum()), float(np.log(max(v0, 1e-300))), len(self.tips)

    def mean_depth(self, b):
        """Mean distance from each node to its descending tips (castor::get_all_node_depths)."""
        n = len(self.par); d = np.zeros(n); nt = np.zeros(n)
        for i in self.post:
            if not self.kids[i]: nt[i] = 1; continue
            tot = 0.0; cnt = 0.0
            for c in self.kids[i]: tot += (d[c] + b[c]) * nt[c]; cnt += nt[c]
            d[i] = tot / cnt; nt[i] = cnt
        return d

    def path_matrix(self):
        """Sparse matrix tips x edges: 1 where the edge lies on the path from the root to the tip."""
        eidx = {e: k for k, e in enumerate(self.edges)}; rows, cols = [], []
        for k, t in enumerate(self.tips):
            x = t
            while x != self.root:
                rows.append(k); cols.append(eidx[x]); x = self.par[x]
        return sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(self.tips), len(self.edges)))


def fit_extension(trees, ys, sds):
    """add_uncertainty_to_tree: tip extension scale * (mix + (1 - mix) * sd / mean(sd)), by AIC of Brownian motion
    (one rate, one root value per tree), Nelder-Mead from (0, 0)."""
    sd_all = np.concatenate(sds); msd = sd_all.mean(); vstd = [s / msd for s in sds]
    def aic(p):
        scale = 10 ** np.clip(p[0], -8, 8); mix = 1 / (1 + np.exp(-np.clip(p[1], -30, 30))); su = sl = 0.0; n = 0
        for tr, y, v in zip(trees, ys, vstd):
            a, b, c, m = tr.loglik_parts(y, (mix + (1 - mix) * v) * scale); su += a; sl += b + c; n += m
        s2 = su / n; ll = -0.5 * (n * np.log(2 * np.pi * s2) + sl + n)
        return -2 * ll + 2 * (1 + len(trees))
    r = minimize(aic, np.zeros(2), method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-6, maxiter=500))
    scale = 10 ** np.clip(r.x[0], -8, 8); mix = 1 / (1 + np.exp(-np.clip(r.x[1], -30, 30)))
    return [(mix + (1 - mix) * v) * scale for v in vstd], scale, mix, r.fun


def permutrate(tree, y, ext, n, rng, nbins=10):
    """Null traits from permuted per-branch rates (repermulize::permutrate, cut_by parent depth)."""
    b = tree.lengths(ext); _, _, _, A = tree.pic(y[:, None], ext, want_asr=True)
    xv = np.zeros(len(tree.par)); xv[tree.tips] = y; xv[tree.internal] = A[:, 0]
    E = np.array(tree.edges); pe = tree.par[E]; rl = np.sqrt(b[E])
    rate = (xv[E] - xv[pe]) / rl
    dep = tree.mean_depth(b)[pe]
    br = np.quantile(dep, np.linspace(0, 1, nbins + 1))
    grp = pd.cut(dep, np.unique(br), right=True, include_lowest=False).codes        # -1 (NA) for the minimum, as in R
    P = tree.path_matrix(); out = np.empty((len(tree.tips), n))
    groups = [np.where(grp == g)[0] for g in np.unique(grp)]
    for j in range(n):
        r2 = rate.copy()
        for g in groups: r2[g] = rate[g][rng.permutation(len(g))]
        out[:, j] = xv[tree.root] + P @ (r2 * rl)
    return out


# ---------------------------------------------------------------- robust regression
def rlm_t(y, G, maxit=20, acc=1e-4):
    """t value of MASS::rlm(y ~ g - 1) (Huber, MAD scale) for every column g of G; y is (k,) or (k, m) matching G."""
    Y = y[:, None] if y.ndim == 1 else y
    gg = (G * G).sum(0); b = (G * Y).sum(0) / np.maximum(gg, 1e-300)
    r = Y - G * b; done = np.zeros(G.shape[1], bool)
    for _ in range(maxit):
        s = np.median(np.abs(r), axis=0) / 0.6745; s = np.maximum(s, 1e-300)
        w = np.minimum(1.0, HUBER_K / np.maximum(np.abs(r / s), 1e-300))
        bn = (w * G * Y).sum(0) / np.maximum((w * G * G).sum(0), 1e-300)
        rn = Y - G * bn
        conv = np.sqrt(((r - rn) ** 2).sum(0) / np.maximum((r ** 2).sum(0), 1e-20)) < acc
        b = np.where(done, b, bn); r = np.where(done, r, rn); fin_s = s if _ == 0 else np.where(done, fin_s, s)
        done |= conv
        if done.all(): break
    k = G.shape[0]; u = r / fin_s
    w = np.minimum(1.0, HUBER_K / np.maximum(np.abs(u), 1e-300))
    S = ((r * w) ** 2).sum(0) / (k - 1)
    pp = (np.abs(u) <= HUBER_K).astype(float); mn = pp.mean(0); kappa = 1 + pp.var(0, ddof=1) / (k * np.maximum(mn, 1e-12) ** 2)
    sd = np.sqrt(S) * kappa / np.maximum(mn, 1e-12)
    se = sd / np.sqrt(np.maximum(gg, 1e-300))
    return b / se


def early_test(yp, Yn, G, a=10.0, p=0.1, block=10):
    """repermulize_test for all columns of G at once: real t, null t with early stopping, normal-approximation p."""
    c = p / (1 + p); fg = rlm_t(yp, G); F = G.shape[1]; nmax = Yn.shape[1]
    bg = np.full((nmax, F), np.nan); stop = np.full(F, nmax); active = np.arange(F); j0 = 0
    while len(active) and j0 < nmax:
        j1 = min(j0 + block, nmax); Ga = G[:, active]
        for j in range(j0, j1): bg[j, active] = rlm_t(Yn[:, j], Ga)
        cnt = np.cumsum(np.abs(bg[:j1, active]) >= np.abs(fg[active]), axis=0)
        n = np.arange(1, j1 + 1)[:, None]; thr = ((a / n) + c) / (1 + c)
        hit = (cnt / n) > thr; hit[:j0] = False
        any_hit = hit.any(0); first = np.argmax(hit, 0)
        stop[active[any_hit]] = first[any_hit] + 1
        for jj, f in zip(first[any_hit], active[any_hit]): bg[jj + 1:, f] = np.nan
        active = active[~any_hit]; j0 = j1
    mu = np.nanmean(bg, 0); sdv = np.nanstd(bg, 0, ddof=1)
    pv = 2 * norm.sf(np.abs(fg - mu) / sdv)
    return fg, pv, stop


# ---------------------------------------------------------------- adaptive shrinkage
def ash_halfuniform(x, s, nullweight=10.0, iters=20000, tol=1e-10):
    """ashr::ash(x, s, mixcompdist='halfuniform', prior='nullbiased', nullweight=10): posterior mean and sd."""
    smin = s.min() / 10; d = (x ** 2 - s ** 2).max(); smax = 2 * np.sqrt(d) if d > 0 else 8 * smin
    mult = np.sqrt(2); npt = int(np.ceil(np.log2(smax / smin) / np.log2(mult)))
    grid = mult ** np.arange(-npt, 1) * smax                      # one point mass at zero and two uniforms per grid value
    lo = np.concatenate([[0.0], -grid, np.zeros(len(grid))]); hi = np.concatenate([[0.0], np.zeros(len(grid)), grid])
    prior = np.ones(len(lo)); prior[0] = nullweight
    X = x[:, None]; S = s[:, None]; width = hi - lo; pm = width == 0
    al = (lo - X) / S; be = (hi - X) / S
    Z = np.where(pm, 1.0, norm.cdf(be) - norm.cdf(al))
    L = np.where(pm, norm.pdf(X / S) / S, Z / np.where(pm, 1.0, width))
    L = np.maximum(L, 1e-300); pi = np.ones(len(lo)) / len(lo)
    for _ in range(iters):
        R = L * pi; R /= R.sum(1, keepdims=True)
        new = R.sum(0) + prior - 1; new = np.maximum(new, 0); new /= new.sum()
        if np.abs(new - pi).max() < tol: pi = new; break
        pi = new
    R = L * pi; R /= R.sum(1, keepdims=True)
    np.seterr(over='ignore', invalid='ignore')
    Zs = np.maximum(Z, 1e-300); pa, pb = norm.pdf(al), norm.pdf(be)
    m1 = np.where(pm, 0.0, X + S * (pa - pb) / Zs)
    al2 = np.where(np.isfinite(al), al, 0); be2 = np.where(np.isfinite(be), be, 0)
    var = np.where(pm, 0.0, S ** 2 * (1 + (al2 * pa - be2 * pb) / Zs - ((pa - pb) / Zs) ** 2))
    small = (~pm) & (Z < 1e-12)                       # numerically degenerate: fall back to uniform moments
    m1 = np.where(small, (lo + hi) / 2, m1); var = np.where(small, width ** 2 / 12, var)
    pmn = (R * m1).sum(1); psd = np.sqrt(np.maximum((R * (np.maximum(var, 0) + m1 ** 2)).sum(1) - pmn ** 2, 1e-300))
    return pmn, psd, pi


# ---------------------------------------------------------------- driver
VARS = {'RS': ('RS_all', 'RS_all_n'), 'RD': ('RD_all', 'RD_all_n'), 'DS': ('DS_all', 'DS_all_n'), 'km': ('km_all', 'km_all_nsite')}


def bh(p):
    p = np.asarray(p); o = np.argsort(p); n = len(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]; return np.minimum(q, 1)


_G = None; _Y = None


def _work(args):
    lo, hi, yp, a, p = args
    return lo, early_test(yp, _Y, _G[:, lo:hi], a=a, p=p)


def run_variable(key, P, T, X, ogs, mi, phylos, se, use_ash, nperm, workers, rng, log):
    global _G, _Y
    col, ncol = VARS[key]
    ok = P[col].notna() & np.isfinite(P[col]) & (P[ncol] >= 10)
    sel = set(m for m in P.index[ok] if m in mi and pd.notna(T.completeness.get(m, np.nan)) and np.isfinite(se.get(m, np.nan)) and se.get(m, 0) > 0)
    trees = [Tree(ph, sel) for ph in phylos]
    trees = [t for t in trees if len(t.tips) >= 3]
    names = [n for t in trees for n in t.tipnames]
    y = P.loc[names, col].to_numpy(float); s = np.array([se[n] for n in names])
    shrunk = False
    if use_ash and key != 'km':                       # a position along the transect has no natural zero
        y, s, _ = ash_halfuniform(y, s); shrunk = True
    cut = np.cumsum([0] + [len(t.tips) for t in trees]); ys = [y[cut[i]:cut[i + 1]] for i in range(len(trees))]
    ss = [s[cut[i]:cut[i + 1]] for i in range(len(trees))]
    t0 = time.time(); exts, scale, mix, aic = fit_extension(trees, ys, ss)
    log(f'{key}: species {len(names)} (trees {[len(t.tips) for t in trees]}), ashr {shrunk}, tip extension scale {scale:.4g} mix {mix:.3f} AIC {aic:.1f} ({time.time() - t0:.0f} s)')
    Ms = [t.pic(np.eye(len(t.tips)), e)[0] for t, e in zip(trees, exts)]
    yp = np.concatenate([M @ yy for M, yy in zip(Ms, ys)])
    nulls = [permutrate(t, yy, e, nperm, rng) for t, yy, e in zip(trees, ys, exts)]
    Yn = np.vstack([M @ nn for M, nn in zip(Ms, nulls)])
    rows = [mi[n] for n in names]; Xs = X[rows].tocsc()                                    # species x families (csc)
    ncar = np.asarray(Xs.sum(0)).ravel(); testable = np.where((ncar >= 5) & (len(names) - ncar >= 5))[0]
    G = np.vstack([(Xs[cut[i]:cut[i + 1]][:, testable].T @ M.T).T for i, M in enumerate(Ms)]).astype(np.float64)
    good = (G ** 2).sum(0) > 0; testable = testable[good]; G = G[:, good]
    log(f'{key}: contrasts {len(yp)}, families tested {len(testable)}, null phenotypes {nperm}')
    _G, _Y = G, Yn
    chunks = [(lo, min(lo + 500, G.shape[1]), yp, 10.0, 0.1) for lo in range(0, G.shape[1], 500)]
    fg = np.full(G.shape[1], np.nan); pv = fg.copy(); st = np.zeros(G.shape[1], int); t0 = time.time()
    if workers > 1:
        import multiprocessing as mp
        with mp.get_context('fork').Pool(workers) as pool:
            for lo, (f, p_, s_) in pool.imap_unordered(_work, chunks):
                hi = lo + len(f); fg[lo:hi] = f; pv[lo:hi] = p_; st[lo:hi] = s_
    else:
        for c in chunks:
            lo, (f, p_, s_) = _work(c); hi = lo + len(f); fg[lo:hi] = f; pv[lo:hi] = p_; st[lo:hi] = s_
    q = np.full(len(pv), np.nan); okp = np.isfinite(pv); q[okp] = bh(pv[okp])
    log(f'{key}: {(q < .05).sum()} families at FDR 5%; median null draws {np.median(st):.0f}, at the maximum {(st == nperm).sum()} ({time.time() - t0:.0f} s)')
    out = pd.DataFrame({'og': [ogs[i] for i in testable], f't_{key}': fg, f'p_{key}': pv, f'q_{key}': q, f'nnull_{key}': st})
    return out.set_index('og'), dict(var=key, species=len(names), scale=scale, mix=mix, ashr=shrunk, tested=len(testable), sig=int((q < .05).sum()))


def load_inputs(IN):
    from Bio import Phylo
    T = pd.read_csv(f'{IN}/genome_traits.tsv', sep='\t', low_memory=False).set_index('mag')
    P = pd.read_csv(f'{IN}/q4_species_pref.tsv', sep='\t').set_index('mag')
    mags = list(T.index); mi = {m: i for i, m in enumerate(mags)}; rows, cols, ogs = [], [], []
    for l in gzip.open(f'{IN}/og_by_species.tsv.gz', 'rt'):
        og, dk, sps = l.rstrip('\n').split('\t'); s = [mi[x] for x in sps.split(',') if x in mi]
        if len(s) < 20: continue
        rows += s; cols += [len(ogs)] * len(s); ogs.append(og)
    X = sp.csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)), shape=(len(mags), len(ogs)))
    phylos = [Phylo.read(f'{IN}/{t}', 'newick') for t in ('bac120.tree', 'ar53.tree')]
    # Fix (2 Dec 2026): a species that is a tip of both trees (five species of sample 48PRr1 in the inputs of the
    # paper) was counted twice, once in each tree. Keep it only in the tree of its GTDB domain (taxonomy_r232.tsv).
    names = [set(c.name for c in ph.get_terminals()) for ph in phylos]; dup = names[0] & names[1]
    if dup:
        tax = pd.read_csv(f'{IN}/taxonomy_r232.tsv', sep='\t').set_index('genome').iloc[:, -1].str.split(';').str[0]
        for m in sorted(dup):
            wrong = 1 if tax.get(m, '') == 'd__Bacteria' else 0
            phylos[wrong].prune(m); print(f'species {m} ({tax.get(m, "")}) is a tip of both trees: removed from',
                                          ('bac120', 'ar53')[wrong], flush=True)
    return T, P, X, ogs, mi, phylos


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('IN'); ap.add_argument('out'); ap.add_argument('--se', required=True)
    ap.add_argument('--ashr', action='store_true'); ap.add_argument('--vars', default='RS,RD,DS,km')
    ap.add_argument('--workers', type=int, default=1); ap.add_argument('--nperm', type=int, default=1000); ap.add_argument('--seed', type=int, default=17)
    a = ap.parse_args()
    T, P, X, ogs, mi, phylos = load_inputs(a.IN)
    S = pd.read_csv(a.se, sep='\t').set_index('mag'); rng = np.random.default_rng(a.seed)
    log = lambda m: print(m, flush=True); res = []; info = []
    for key in a.vars.split(','):
        r, i = run_variable(key, P, T, X, ogs, mi, phylos, S[f'se_{key}'].to_dict(), a.ashr, a.nperm, a.workers, rng, log)
        res.append(r); info.append(i)
    pd.concat(res, axis=1).to_csv(a.out + '.tsv.gz', sep='\t', float_format='%.4g')
    pd.DataFrame(info).to_csv(a.out + '_info.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
