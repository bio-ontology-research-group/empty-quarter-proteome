#!/usr/bin/env python3
"""
Shared statistical utilities for Package 3 (gene-level statistics).

Conforms to DATA.md rules:
- Plain Python 3.11 using only the standard library, numpy, and pandas.
- scipy is used ONLY behind a try/except with a pure-numpy/stdlib fallback.
- Provides genome-level bootstrap (>= 2,000 draws), genome-level sign-flip
  permutation tests, Benjamini-Hochberg FDR control, Spearman correlation,
  Mantel-Haenszel estimators, empirical-Bayes shrinkage, and Schur-complement
  conditional/fixed-effects logistic regression.
"""

from __future__ import annotations

import gzip
import math
import os
from pathlib import Path
from typing import Callable, Iterable, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

# Optional scipy import behind try/except and environment variable toggle for testing fallback
_FORCE_NO_SCIPY = os.environ.get("PKG3_NO_SCIPY", "0") == "1"
try:
    if _FORCE_NO_SCIPY:
        raise ImportError("Forced numpy fallback via PKG3_NO_SCIPY=1")
    from scipy import special as _sp_special
    from scipy import stats as _sp_stats

    HAS_SCIPY = True
except Exception:
    _sp_special = None
    _sp_stats = None
    HAS_SCIPY = False


# ---------------------------------------------------------------------------
# Basic probability distributions (with pure-numpy/math fallbacks)
# ---------------------------------------------------------------------------


def norm_cdf(x: float | np.ndarray) -> float | np.ndarray:
    """Standard normal cumulative distribution function."""
    if HAS_SCIPY:
        return _sp_special.ndtr(x)
    if isinstance(x, np.ndarray):
        vec_erf = np.vectorize(math.erf, otypes=[np.float64])
        return 0.5 * (1.0 + vec_erf(x / math.sqrt(2.0)))
    return 0.5 * (1.0 + math.erf(float(x) / math.sqrt(2.0)))


def norm_sf(x: float | np.ndarray) -> float | np.ndarray:
    """Standard normal survival function 1 - Phi(x)."""
    if HAS_SCIPY:
        return _sp_special.ndtr(-x)
    if isinstance(x, np.ndarray):
        vec_erfc = np.vectorize(math.erfc, otypes=[np.float64])
        return 0.5 * vec_erfc(x / math.sqrt(2.0))
    return 0.5 * math.erfc(float(x) / math.sqrt(2.0))


def norm_two_sided_p(z: float | np.ndarray) -> float | np.ndarray:
    """Two-sided p-value from a standard normal z-score."""
    az = np.abs(z)
    p = 2.0 * norm_sf(az)
    return np.clip(p, 0.0, 1.0) if isinstance(z, np.ndarray) else float(min(max(p, 0.0), 1.0))


def norm_ppf(p: float) -> float:
    """Standard normal inverse CDF (Acklam's rational approximation, error < 1.15e-9)."""
    if not (0.0 < p < 1.0):
        if p <= 0.0:
            return -math.inf
        if p >= 1.0:
            return math.inf
        return math.nan
    if HAS_SCIPY:
        return float(_sp_special.ndtri(p))

    a = (
        -3.969683028665376e01,
        2.209460984245205e02,
        -2.759285104469687e02,
        1.383577518672690e02,
        -3.066479806614716e01,
        2.506628277459239e00,
    )
    b = (
        -5.447609879822406e01,
        1.615858368580409e02,
        -1.556989798598866e02,
        6.680131188771972e01,
        -1.328068155288572e01,
    )
    c = (
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e00,
        -2.549732539343734e00,
        4.374664141464968e00,
        2.938163982698783e00,
    )
    d = (
        7.784695709041462e-03,
        3.224671290700398e-01,
        2.445134137142996e00,
        3.754408661907416e00,
    )
    p_low = 0.02425
    p_high = 1.0 - p_low
    if p < p_low:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / (
            (((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0
        )
    if p <= p_high:
        q = p - 0.5
        r = q * q
        return (
            (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5])
            * q
            / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0)
        )
    q = math.sqrt(-2.0 * math.log(1.0 - p))
    return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / (
        (((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0
    )


def chi2_sf(x: float, df: int = 1) -> float:
    """Survival function of chi-squared distribution with df degrees of freedom."""
    if math.isnan(x) or df <= 0:
        return math.nan
    if x <= 0.0:
        return 1.0
    if HAS_SCIPY:
        return float(_sp_stats.chi2.sf(x, df))
    if df == 1:
        return float(2.0 * norm_sf(math.sqrt(x)))
    if df == 2:
        return float(math.exp(-0.5 * x))
    # Wilson-Hilferty normal approximation for general df > 2
    k = float(df)
    z = ((x / k) ** (1.0 / 3.0) - (1.0 - 2.0 / (9.0 * k))) / math.sqrt(2.0 / (9.0 * k))
    return float(norm_sf(z))


# ---------------------------------------------------------------------------
# Benjamini-Hochberg False Discovery Rate
# ---------------------------------------------------------------------------


def bh_fdr(p_values: Sequence[float] | np.ndarray) -> Tuple[np.ndarray, int]:
    """
    Benjamini-Hochberg step-up FDR control.
    Returns (q_values, n_tests) where NaNs in p_values remain NaN and n_tests
    is the count of non-NaN tests adjusted in this family.
    """
    p_arr = np.asarray(p_values, dtype=np.float64)
    q_arr = np.full_like(p_arr, np.nan, dtype=np.float64)
    valid = np.isfinite(p_arr)
    m = int(np.sum(valid))
    if m == 0:
        return q_arr, 0

    pv = np.clip(p_arr[valid], 0.0, 1.0)
    order = np.argsort(pv)
    ranked_p = pv[order]
    ranks = np.arange(1, m + 1, dtype=np.float64)
    raw_q = ranked_p * (float(m) / ranks)
    # Enforce monotonicity from largest to smallest rank
    q_sorted = np.minimum.accumulate(raw_q[::-1])[::-1]
    q_sorted = np.clip(q_sorted, 0.0, 1.0)

    q_valid = np.empty_like(pv)
    q_valid[order] = q_sorted
    q_arr[valid] = q_valid
    return q_arr, m


# ---------------------------------------------------------------------------
# Rank correlation (Spearman) with tie handling
# ---------------------------------------------------------------------------


def rankdata_average(a: np.ndarray) -> np.ndarray:
    """Compute 1-based midranks (average rank for ties) in pure numpy."""
    arr = np.asarray(a, dtype=np.float64)
    n = arr.size
    if n == 0:
        return np.array([], dtype=np.float64)
    sorter = np.argsort(arr, kind="mergesort")
    inv = np.empty(n, dtype=np.int64)
    inv[sorter] = np.arange(n, dtype=np.int64)
    sorted_arr = arr[sorter]
    obs = np.concatenate(([True], sorted_arr[1:] != sorted_arr[:-1]))
    dense = np.cumsum(obs)
    count = np.concatenate((np.nonzero(obs)[0], [n]))
    midranks = 0.5 * (count[dense] + count[dense - 1] + 1.0)
    return midranks[inv]


def spearman_corr(x: np.ndarray, y: np.ndarray) -> Tuple[float, float]:
    """
    Compute Spearman rank correlation (rho, two-sided p-value) between x and y,
    dropping pairs with NaN/Inf.
    """
    x_arr = np.asarray(x, dtype=np.float64)
    y_arr = np.asarray(y, dtype=np.float64)
    mask = np.isfinite(x_arr) & np.isfinite(y_arr)
    n = int(np.sum(mask))
    if n < 3:
        return math.nan, math.nan
    xv = x_arr[mask]
    yv = y_arr[mask]
    if np.all(xv == xv[0]) or np.all(yv == yv[0]):
        return math.nan, math.nan

    rx = rankdata_average(xv)
    ry = rankdata_average(yv)
    rx_c = rx - np.mean(rx)
    ry_c = ry - np.mean(ry)
    denom = math.sqrt(float(np.sum(rx_c * rx_c) * np.sum(ry_c * ry_c)))
    if denom <= 0.0:
        return math.nan, math.nan
    rho = float(np.sum(rx_c * ry_c) / denom)
    rho = max(-1.0, min(1.0, rho))
    if abs(rho) >= 1.0 - 1e-15:
        return rho, 0.0
    # Student-t / Fisher-z approximation for single-sample p-value
    if HAS_SCIPY:
        t_stat = rho * math.sqrt((n - 2.0) / max(1e-15, 1.0 - rho * rho))
        pval = float(2.0 * _sp_stats.t.sf(abs(t_stat), df=n - 2))
    else:
        z = math.atanh(rho) * math.sqrt(max(1.0, n - 3.0))
        pval = float(norm_two_sided_p(z))
    return rho, pval


# ---------------------------------------------------------------------------
# Genome-level bootstrap & sign-flip permutation helpers
# ---------------------------------------------------------------------------


def sign_flip_pvalue(
    diffs: np.ndarray,
    n_perm: int = 10000,
    rng: Optional[np.random.Generator] = None,
) -> float:
    """
    Exact (when n_genomes <= 14) or Monte Carlo sign-flip two-sided p-value
    testing whether the symmetric distribution of genome-level differences has mean 0.
    For n == 1, returns NaN (cannot sign-flip a single unit).
    """
    d = np.asarray(diffs, dtype=np.float64)
    d = d[np.isfinite(d)]
    g = d.size
    if g < 2:
        return math.nan
    obs = abs(float(np.sum(d)))
    if obs == 0.0:
        return 1.0

    if g <= 14:
        # Exact enumeration over all 2^g sign flips
        n_all = 1 << g
        idx = np.arange(n_all, dtype=np.int64)[:, None]
        bits = (idx >> np.arange(g, dtype=np.int64)) & 1
        signs = np.where(bits == 1, 1.0, -1.0)
        perm_totals = np.abs(signs @ d)
        ge = int(np.sum(perm_totals >= obs - 1e-12))
        return float(ge / n_all)

    if rng is None:
        rng = np.random.default_rng(42)
    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, g))
    perm_totals = np.abs(signs @ d)
    ge = int(np.sum(perm_totals >= obs - 1e-12))
    return float((ge + 1.0) / (n_perm + 1.0))


def bootstrap_pvalue_from_draws(
    boot_draws: np.ndarray,
    null_value: float = 0.0,
    point_estimate: Optional[float] = None,
    df: Optional[int] = None,
) -> float:
    """
    Two-sided bootstrap p-value from bootstrap draws (testing H0: theta == null_value).
    Uses the tail-probability inversion 2 * min(P(theta* <= null), P(theta* >= null))
    with a Student-t (when df is given) or normal fallback when all draws lie strictly
    on one side of null_value so p-values are not artificially floored at 1/B for strong
    effects while accounting for finite-cluster degrees of freedom.
    """
    draws = np.asarray(boot_draws, dtype=np.float64)
    draws = draws[np.isfinite(draws)]
    b = draws.size
    if b < 10:
        return math.nan
    le = float(np.sum(draws <= null_value))
    ge = float(np.sum(draws >= null_value))
    p_tail = 2.0 * min((le + 1.0) / (b + 1.0), (ge + 1.0) / (b + 1.0))
    p_tail = min(1.0, p_tail)

    sd = float(np.std(draws, ddof=1))
    est = (
        float(np.mean(draws))
        if point_estimate is None or not math.isfinite(point_estimate)
        else float(point_estimate)
    )
    if sd > 1e-12:
        if df is not None and df >= 1:
            # Finite-cluster Bessel correction sqrt(G / (G - 1)) where G = df + 1
            g_clusters = float(df + 1)
            bessel = math.sqrt(g_clusters / max(1.0, float(df)))
            t_stat = abs(est - null_value) / (sd * bessel)
            if HAS_SCIPY:
                p_param = float(2.0 * _sp_stats.t.sf(t_stat, df=df))
            else:
                z_eq = math.sqrt(float(df) * math.log(1.0 + (t_stat * t_stat) / float(df))) * (
                    1.0 - 1.0 / (4.0 * float(df))
                )
                p_param = float(norm_two_sided_p(z_eq))
            if le == 0 or ge == 0:
                return min(p_tail, p_param)
            return max(p_tail, p_param)
        elif le == 0 or ge == 0:
            t_stat = abs(est - null_value) / sd
            p_norm = float(norm_two_sided_p(t_stat))
            return min(p_tail, p_norm)
    return p_tail


def bootstrap_ratio_of_ratios_by_genome(
    exp_nN: np.ndarray,
    exp_Nsites: np.ndarray,
    exp_nS: np.ndarray,
    exp_Ssites: np.ndarray,
    int_nN: np.ndarray,
    int_Nsites: np.ndarray,
    int_nS: np.ndarray,
    int_Ssites: np.ndarray,
    n_boot: int = 2000,
    rng: Optional[np.random.Generator] = None,
) -> dict:
    """
    Compute pooled exported/internal ratio of omega = (nN/Nsites)/(nS/Ssites),
    with genome-level bootstrap 95% CI and genome sign-flip p-value.
    Each input array has length G (one entry per genome).
    """
    if rng is None:
        rng = np.random.default_rng(42)

    g = len(exp_nN)
    tot_exp_nN = float(np.sum(exp_nN))
    tot_exp_Ns = float(np.sum(exp_Nsites))
    tot_exp_nS = float(np.sum(exp_nS))
    tot_exp_Ss = float(np.sum(exp_Ssites))

    tot_int_nN = float(np.sum(int_nN))
    tot_int_Ns = float(np.sum(int_Nsites))
    tot_int_nS = float(np.sum(int_nS))
    tot_int_Ss = float(np.sum(int_Ssites))

    omega_exp = (
        (tot_exp_nN / tot_exp_Ns) / (tot_exp_nS / tot_exp_Ss)
        if (tot_exp_Ns > 0 and tot_exp_nS > 0 and tot_exp_Ss > 0)
        else math.nan
    )
    omega_int = (
        (tot_int_nN / tot_int_Ns) / (tot_int_nS / tot_int_Ss)
        if (tot_int_Ns > 0 and tot_int_nS > 0 and tot_int_Ss > 0)
        else math.nan
    )
    ratio = (
        omega_exp / omega_int
        if (math.isfinite(omega_exp) and math.isfinite(omega_int) and omega_int > 0)
        else math.nan
    )

    if g < 2 or not math.isfinite(ratio) or ratio <= 0:
        # When g == 1, compute within-genome Woolf log-ratio SE and 95% CI if counts are positive
        p_val, ci_l, ci_h = math.nan, math.nan, math.nan
        if g == 1 and math.isfinite(ratio) and ratio > 0 and tot_exp_nN > 0 and tot_int_nN > 0:
            se_log = math.sqrt(
                1.0 / max(1.0, tot_exp_nN)
                + 1.0 / max(1.0, tot_exp_nS)
                + 1.0 / max(1.0, tot_int_nN)
                + 1.0 / max(1.0, tot_int_nS)
            )
            p_val = float(norm_two_sided_p(math.log(ratio) / se_log))
            ci_l = math.exp(math.log(ratio) - 1.959964 * se_log)
            ci_h = math.exp(math.log(ratio) + 1.959964 * se_log)
        return {
            "omega_exported": omega_exp,
            "omega_internal": omega_int,
            "ratio_exp_vs_int": ratio,
            "ci95_low": ci_l,
            "ci95_high": ci_h,
            "p_value": p_val,
            "p_signflip": math.nan,
            "boot_draws": np.array([], dtype=np.float64),
        }

    # Vectorized genome bootstrap: sample G genomes with replacement n_boot times
    idx = rng.integers(0, g, size=(n_boot, g))
    b_exp_nN = np.sum(exp_nN[idx], axis=1)
    b_exp_Ns = np.sum(exp_Nsites[idx], axis=1)
    b_exp_nS = np.sum(exp_nS[idx], axis=1)
    b_exp_Ss = np.sum(exp_Ssites[idx], axis=1)

    b_int_nN = np.sum(int_nN[idx], axis=1)
    b_int_Ns = np.sum(int_Nsites[idx], axis=1)
    b_int_nS = np.sum(int_nS[idx], axis=1)
    b_int_Ss = np.sum(int_Ssites[idx], axis=1)

    valid = (
        (b_exp_Ns > 0)
        & (b_exp_nS > 0)
        & (b_exp_Ss > 0)
        & (b_int_Ns > 0)
        & (b_int_nS > 0)
        & (b_int_Ss > 0)
        & (b_int_nN > 0)
        & (b_exp_nN > 0)
    )
    boot_ratios = np.full(n_boot, np.nan, dtype=np.float64)
    if np.any(valid):
        om_e = (b_exp_nN[valid] / b_exp_Ns[valid]) / (b_exp_nS[valid] / b_exp_Ss[valid])
        om_i = (b_int_nN[valid] / b_int_Ns[valid]) / (b_int_nS[valid] / b_int_Ss[valid])
        boot_ratios[valid] = om_e / om_i

    finite_ratios = boot_ratios[np.isfinite(boot_ratios) & (boot_ratios > 0)]
    if finite_ratios.size >= 20:
        ci_low, ci_high = np.percentile(finite_ratios, [2.5, 97.5])
        p_boot = bootstrap_pvalue_from_draws(
            np.log(finite_ratios), null_value=0.0, point_estimate=math.log(ratio), df=max(2, g - 1)
        )
    else:
        ci_low, ci_high, p_boot = math.nan, math.nan, math.nan

    # Per-genome log-ratio sign-flip test (using Haldane +0.5 continuity correction per genome)
    om_e_g = ((exp_nN + 0.5) / np.maximum(1.0, exp_Nsites)) / ((exp_nS + 0.5) / np.maximum(1.0, exp_Ssites))
    om_i_g = ((int_nN + 0.5) / np.maximum(1.0, int_Nsites)) / ((int_nS + 0.5) / np.maximum(1.0, int_Ssites))
    has_both = (exp_Nsites > 0) & (int_Nsites > 0) & ((exp_nN + exp_nS) > 0) & ((int_nN + int_nS) > 0)
    log_diffs = np.log(om_e_g[has_both] / om_i_g[has_both])
    p_sf = sign_flip_pvalue(log_diffs, n_perm=10000, rng=rng)

    # Primary p-value: bootstrap p-value on log-ratio (or sign-flip if bootstrap unavailable)
    p_val = p_boot if math.isfinite(p_boot) else p_sf

    return {
        "omega_exported": omega_exp,
        "omega_internal": omega_int,
        "ratio_exp_vs_int": ratio,
        "ci95_low": float(ci_low),
        "ci95_high": float(ci_high),
        "p_value": float(p_val) if math.isfinite(p_val) else math.nan,
        "p_signflip": float(p_sf) if math.isfinite(p_sf) else math.nan,
        "boot_draws": finite_ratios,
    }


# ---------------------------------------------------------------------------
# Empirical-Bayes gene-level pN/pS shrinkage (Gamma-Poisson / Beta-Binomial)
# ---------------------------------------------------------------------------


def compute_eb_pnp_s(
    df: pd.DataFrame,
    nN_col: str = "nN_total",
    nS_col: str = "nS_total",
    Nsites_col: str = "N_sites",
    Ssites_col: str = "S_sites",
    genome_col: str = "genome",
) -> pd.DataFrame:
    """
    Compute Empirical-Bayes shrunk gene-level pN/pS toward each genome's mean.

    Model explanation:
    For each gene i in genome g, let n_{N,i} and n_{S,i} be observed protein-changing
    and silent variable positions, and N_i, S_i be the Nei-Gojobori site counts.
    Conditional on total variable sites m_i = n_{N,i} + n_{S,i},
        n_{N,i} | m_i, omega_i ~ Binomial(m_i, theta_i)
    where theta_i = (omega_i * r_i) / (omega_i * r_i + 1) and r_i = N_i / S_i.
    Equivalently, under a conjugate Gamma-Poisson / Beta-Binomial prior centered at
    the genome mean omega_g = (sum_j n_{N,j} / sum_j N_j) / (sum_j n_{S,j} / sum_j S_j),
    the prior expected proportion of N variants in gene i is:
        theta_{0,i} = (omega_g * r_i) / (omega_g * r_i + 1)
    With prior precision (effective pseudocount) M_g estimated by empirical-Bayes
    method of moments from the between-gene overdispersion of n_{N,i}/m_i in genome g,
    the posterior Beta(M_g * theta_{0,i} + n_{N,i}, M_g * (1 - theta_{0,i}) + n_{S,i})
    yields the shrunk estimator:
        omega_i^EB = (S_i / N_i) * (n_{N,i} + M_g * theta_{0,i}) / (n_{S,i} + M_g * (1 - theta_{0,i}))

    Properties:
    - When m_i = 0, omega_i^EB == omega_g (shrinks exactly to the genome mean).
    - When m_i is large, omega_i^EB -> (n_{N,i} / N_i) / (n_{S,i} / S_i) (raw gene pN/pS).
    - Distinguishes a conserved gene with (nN=0, nS=10) from an uninformative gene with (nN=0, nS=0).
    """
    out = df.copy()
    nN = out[nN_col].to_numpy(dtype=np.float64)
    nS = out[nS_col].to_numpy(dtype=np.float64)
    Ns = np.maximum(1e-6, out[Nsites_col].to_numpy(dtype=np.float64))
    Ss = np.maximum(1e-6, out[Ssites_col].to_numpy(dtype=np.float64))
    r = Ns / Ss
    m = nN + nS

    valid_raw = (nS > 0) & (Ns > 0) & (Ss > 0)
    safe_nS = np.where(valid_raw, nS, 1.0)
    raw_pNpS = np.where(valid_raw, (nN / Ns) / (safe_nS / Ss), np.nan)
    eb_pNpS = np.empty(len(out), dtype=np.float64)
    genome_omega_arr = np.empty(len(out), dtype=np.float64)
    prior_M_arr = np.empty(len(out), dtype=np.float64)

    genomes = out[genome_col].to_numpy()
    for g_val, idx in out.groupby(genome_col, sort=False).groups.items():
        pos = np.asarray(list(idx), dtype=np.int64)
        g_nN = nN[pos]
        g_nS = nS[pos]
        g_Ns = Ns[pos]
        g_Ss = Ss[pos]
        g_r = r[pos]
        g_m = m[pos]

        sum_nN = float(np.sum(g_nN))
        sum_nS = float(np.sum(g_nS))
        sum_Ns = float(np.sum(g_Ns))
        sum_Ss = float(np.sum(g_Ss))

        if sum_nS > 0 and sum_nN > 0:
            omega_g = (sum_nN / sum_Ns) / (sum_nS / sum_Ss)
        else:
            omega_g = 0.25

        theta_0 = (omega_g * g_r) / (omega_g * g_r + 1.0)

        # Method-of-moments estimation of Beta-Binomial concentration M_g
        inform = g_m >= 3
        if np.sum(inform) >= 10:
            y = g_nN[inform] / g_m[inform]
            th0 = theta_0[inform]
            mm = g_m[inform]
            var_obs = float(np.mean((y - th0) ** 2))
            var_bin = float(np.mean(th0 * (1.0 - th0) / mm))
            excess = max(0.0, var_obs - var_bin)
            denom_term = float(np.mean(th0 * (1.0 - th0) * (1.0 - 1.0 / mm)))
            if excess > 1e-6 and denom_term > 1e-6:
                rho_bb = min(0.5, excess / denom_term)
                M_g = (1.0 - rho_bb) / max(1e-4, rho_bb)
                M_g = float(np.clip(M_g, 3.0, 30.0))
            else:
                M_g = 10.0
        else:
            M_g = 10.0

        alpha_0 = M_g * theta_0
        beta_0 = M_g * (1.0 - theta_0)
        omega_eb = (1.0 / g_r) * ((g_nN + alpha_0) / (g_nS + beta_0))

        eb_pNpS[pos] = omega_eb
        genome_omega_arr[pos] = omega_g
        prior_M_arr[pos] = M_g

    out["raw_pNpS"] = raw_pNpS
    out["eb_pNpS"] = eb_pNpS
    out["log_eb_pNpS"] = np.log(np.maximum(1e-8, eb_pNpS))
    out["genome_mean_pNpS"] = genome_omega_arr
    out["eb_prior_M"] = prior_M_arr
    return out


# ---------------------------------------------------------------------------
# Schur-complement fixed-effects / conditional logistic regression
# ---------------------------------------------------------------------------


def fit_stratified_logit(
    y: np.ndarray,
    X: np.ndarray,
    stratum_ids: np.ndarray,
    weights: Optional[np.ndarray] = None,
    max_iter: int = 25,
    tol: float = 1e-6,
    ridge: float = 1e-3,
    return_internals: bool = False,
):
    """
    Fit logistic regression logit P(y_si = 1) = alpha_s + X_si @ beta
    with stratum fixed effects alpha_s profiled out analytically via the
    Schur complement of the block-diagonal stratum Hessian.

    Drops uninformative strata (where all y_si == 0 or all y_si == 1).
    Applies the Cox-Snell / Hahn-Newey degrees-of-freedom bias adjustment
    (N_inf - S_inf) / N_inf for fixed-effects binary logit when strata are small.
    Returns (beta, cov_beta) or (beta, cov_beta, internals_dict) if return_internals=True.
    """
    y_arr = np.asarray(y, dtype=np.float64)
    X_arr = np.asarray(X, dtype=np.float64)
    if X_arr.ndim == 1:
        X_arr = X_arr[:, None]
    n, k = X_arr.shape
    w_sample = np.ones(n, dtype=np.float64) if weights is None else np.asarray(weights, dtype=np.float64)

    # Identify informative strata (having both y=0 and y=1 with positive weight)
    _, s_inv = np.unique(stratum_ids, return_inverse=True)
    n_strata = int(s_inv.max()) + 1 if n > 0 else 0
    if n_strata == 0:
        if return_internals:
            return np.full(k, np.nan), np.full((k, k), np.nan), {}
        return np.full(k, np.nan), np.full((k, k), np.nan)

    s_wt = np.bincount(s_inv, weights=w_sample, minlength=n_strata)
    s_y1 = np.bincount(s_inv, weights=w_sample * y_arr, minlength=n_strata)
    s_y0 = s_wt - s_y1
    inform_stratum = (s_y1 > 0) & (s_y0 > 0)
    keep = inform_stratum[s_inv] & (w_sample > 0)
    if int(np.sum(keep)) < k + 2:
        if return_internals:
            return np.full(k, np.nan), np.full((k, k), np.nan), {}
        return np.full(k, np.nan), np.full((k, k), np.nan)

    yk = y_arr[keep]
    Xk = X_arr[keep]
    wk = w_sample[keep]
    _, sk = np.unique(s_inv[keep], return_inverse=True)
    S = int(sk.max()) + 1

    # Initialize alpha_s at log(mean_y / (1 - mean_y)) per stratum, beta = 0
    sw = np.bincount(sk, weights=wk, minlength=S)
    sy = np.bincount(sk, weights=wk * yk, minlength=S)
    p0 = np.clip(sy / np.maximum(1e-12, sw), 1e-4, 1.0 - 1e-4)
    alpha = np.log(p0 / (1.0 - p0))
    beta = np.zeros(k, dtype=np.float64)

    for _ in range(max_iter):
        eta = alpha[sk] + Xk @ beta
        eta = np.clip(eta, -15.0, 15.0)
        p = 1.0 / (1.0 + np.exp(-eta))
        w_glm = wk * np.maximum(1e-6, p * (1.0 - p))
        res = wk * (yk - p)

        W_s = np.bincount(sk, weights=w_glm, minlength=S)
        W_s_safe = np.maximum(1e-12, W_s)
        R_s = np.bincount(sk, weights=res, minlength=S)

        # Within-stratum Fisher-weight-centered X
        X_bar_s = np.zeros((S, k), dtype=np.float64)
        for j in range(k):
            X_bar_s[:, j] = np.bincount(sk, weights=w_glm * Xk[:, j], minlength=S) / W_s_safe
        X_tilde = Xk - X_bar_s[sk]

        # Schur complement score and Hessian for beta
        grad_beta = X_tilde.T @ res - ridge * beta
        H_beta = (X_tilde * w_glm[:, None]).T @ X_tilde + ridge * np.eye(k)

        try:
            d_beta = np.linalg.solve(H_beta, grad_beta)
        except np.linalg.LinAlgError:
            d_beta = np.linalg.lstsq(H_beta, grad_beta, rcond=None)[0]

        # Back-substitute for d_alpha
        d_alpha = (R_s / W_s_safe) - (X_bar_s @ d_beta)

        step = 1.0
        max_step = max(float(np.max(np.abs(d_beta))), float(np.max(np.abs(d_alpha))))
        if max_step > 2.0:
            step = 2.0 / max_step

        beta = np.clip(beta + step * d_beta, -12.0, 12.0)
        alpha = np.clip(alpha + step * d_alpha, -15.0, 15.0)

        if float(np.max(np.abs(step * d_beta))) < tol and float(np.max(np.abs(step * d_alpha))) < tol:
            break

    # Final covariance matrix and degrees-of-freedom correction (N_eff - S) / N_eff
    eta = np.clip(alpha[sk] + Xk @ beta, -15.0, 15.0)
    p = 1.0 / (1.0 + np.exp(-eta))
    w_glm = wk * np.maximum(1e-6, p * (1.0 - p))
    res = wk * (yk - p)
    W_s = np.maximum(1e-12, np.bincount(sk, weights=w_glm, minlength=S))
    X_bar_s = np.zeros((S, k), dtype=np.float64)
    for j in range(k):
        X_bar_s[:, j] = np.bincount(sk, weights=w_glm * Xk[:, j], minlength=S) / W_s
    X_tilde = Xk - X_bar_s[sk]
    H_beta = (X_tilde * w_glm[:, None]).T @ X_tilde + ridge * np.eye(k)

    n_eff = float(len(yk))
    df_factor = max(0.5, (n_eff - float(S)) / max(1.0, n_eff))
    beta_corr = beta * df_factor
    try:
        cov_beta = np.linalg.inv(H_beta) * (df_factor**2)
    except np.linalg.LinAlgError:
        cov_beta = np.full((k, k), np.nan)

    if return_internals:
        return (
            beta_corr,
            cov_beta,
            {
                "keep": keep,
                "X_tilde": X_tilde,
                "w_glm": w_glm,
                "res": res,
                "df_factor": df_factor,
                "H_beta": H_beta,
            },
        )
    return beta_corr, cov_beta


def bootstrap_stratified_logit_by_genome(
    y: np.ndarray,
    X: np.ndarray,
    stratum_ids: np.ndarray,
    genome_ids: np.ndarray,
    n_boot: int = 2000,
    rng: Optional[np.random.Generator] = None,
) -> dict:
    """
    Fit stratified (conditional/fixed-effects) logistic regression and compute
    cluster-bootstrap 95% CIs and p-values by resampling genomes with replacement.

    Uses the converged Schur-complement per-genome score vectors s_g and information
    matrices H_g from `fit_stratified_logit` so bootstrap draws are fast and
    numerically stable.
    """
    if rng is None:
        rng = np.random.default_rng(42)

    y_arr = np.asarray(y, dtype=np.float64)
    X_arr = np.asarray(X, dtype=np.float64)
    if X_arr.ndim == 1:
        X_arr = X_arr[:, None]
    n, k = X_arr.shape

    beta_hat, cov_hat, internals = fit_stratified_logit(
        y_arr, X_arr, stratum_ids, return_internals=True
    )
    if np.any(~np.isfinite(beta_hat)) or not internals:
        return {
            "beta": beta_hat,
            "se": np.full(k, np.nan),
            "ci95_low": np.full(k, np.nan),
            "ci95_high": np.full(k, np.nan),
            "p_value": np.full(k, np.nan),
            "boot_draws": np.empty((0, k), dtype=np.float64),
        }

    keep = internals["keep"]
    X_tilde = internals["X_tilde"]
    w_glm = internals["w_glm"]
    res = internals["res"]
    df_factor = internals["df_factor"]

    unique_genomes, g_inv = np.unique(genome_ids[keep], return_inverse=True)
    G = len(unique_genomes)
    if G < 2:
        se = np.sqrt(np.maximum(1e-12, np.diag(cov_hat)))
        z = beta_hat / se
        p_val = norm_two_sided_p(z)
        return {
            "beta": beta_hat,
            "se": se,
            "ci95_low": np.clip(beta_hat - 1.959964 * se, -15.0, 15.0),
            "ci95_high": np.clip(beta_hat + 1.959964 * se, -15.0, 15.0),
            "p_value": np.atleast_1d(p_val),
            "boot_draws": np.empty((0, k), dtype=np.float64),
        }

    # Aggregate score vectors s_g (G x k) and Hessian matrices H_g (G x k x k) per informative genome
    score_g = np.zeros((G, k), dtype=np.float64)
    hess_g = np.zeros((G, k, k), dtype=np.float64)
    obs_scores = X_tilde * res[:, None]
    for j in range(k):
        score_g[:, j] = np.bincount(g_inv, weights=obs_scores[:, j], minlength=G)
        for l in range(j, k):
            h_jl = np.bincount(g_inv, weights=w_glm * X_tilde[:, j] * X_tilde[:, l], minlength=G)
            hess_g[:, j, l] = h_jl
            hess_g[:, l, j] = h_jl

    # Center per-genome scores so sum_g score_g == 0 at the full-sample MLE
    score_g = score_g - np.mean(score_g, axis=0, keepdims=True)

    # Resample genomes n_boot times
    idx = rng.integers(0, G, size=(n_boot, G))
    counts = np.zeros((n_boot, G), dtype=np.float64)
    for b in range(n_boot):
        counts[b] = np.bincount(idx[b], minlength=G)

    boot_scores = counts @ score_g  # (n_boot, k)
    boot_hess = np.einsum("bg,gjl->bjl", counts, hess_g) + 1e-2 * np.eye(k)[None, :, :]
    boot_d_beta = np.linalg.solve(boot_hess, boot_scores[..., None])[..., 0]
    boot_betas = np.clip(beta_hat[None, :] + df_factor * boot_d_beta, -15.0, 15.0)

    ci_low = np.percentile(boot_betas, 2.5, axis=0)
    ci_high = np.percentile(boot_betas, 97.5, axis=0)
    se = np.std(boot_betas, axis=0, ddof=1)
    p_vals = np.array(
        [
            bootstrap_pvalue_from_draws(
                boot_betas[:, j], null_value=0.0, point_estimate=float(beta_hat[j]), df=max(1, G - 1)
            )
            for j in range(k)
        ],
        dtype=np.float64,
    )

    return {
        "beta": beta_hat,
        "se": se,
        "ci95_low": ci_low,
        "ci95_high": ci_high,
        "p_value": p_vals,
        "boot_draws": boot_betas,
    }


# ---------------------------------------------------------------------------
# File I/O helpers
# ---------------------------------------------------------------------------


def resolve_out_paths(out_arg: str, default_stem: str) -> Tuple[Path, Path]:
    """
    Given an --out argument (either a directory path or a file path ending in
    .tsv / .tsv.gz / .txt), return (tsv_path, summary_txt_path) and create
    parent directories.
    """
    p = Path(out_arg)
    name = p.name
    if name.endswith(".tsv.gz"):
        stem = name[:-7]
        parent = p.parent
        parent.mkdir(parents=True, exist_ok=True)
        return p, parent / f"{stem}_summary.txt"
    if name.endswith(".tsv") or name.endswith(".txt"):
        stem = p.stem
        parent = p.parent
        parent.mkdir(parents=True, exist_ok=True)
        return p, parent / f"{stem}_summary.txt"
    # Treat as output directory
    p.mkdir(parents=True, exist_ok=True)
    return p / f"{default_stem}.tsv", p / f"{default_stem}_summary.txt"


def parse_bool_series(s: pd.Series) -> np.ndarray:
    """Robustly parse boolean column from TSV (True/False, 1/0, 'True'/'False')."""
    if s.dtype == bool:
        return s.to_numpy(dtype=bool)
    return s.astype(str).str.strip().str.lower().isin(["true", "1", "t", "yes"]).to_numpy(dtype=bool)
