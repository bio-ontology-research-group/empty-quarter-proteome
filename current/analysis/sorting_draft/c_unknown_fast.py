#!/usr/bin/env python3
"""
Script 4: c_unknown_fast.py
Hypothesis C ("unknown because fast"):
(i)   Within genome and length class (and coverage class), probability that a gene is
      unknown (dark == True) as a function of its selective constraint:
      - Empirical-Bayes shrunk gene-level pN/pS (Beta-Binomial / Gamma-Poisson shrinkage
        toward the genome mean).
      - Dose-response across deciles (D1..D10) of shrunk pN/pS.
      - Conditional / fixed-effects logistic slope of dark ~ log(eb_pNpS) stratified by
        (genome, length_class, cov_class) with genome bootstrap (>= 2,000 draws), per phylum.
(ii)  Mediation analysis: odds ratio of export -> unknown before and after adjusting for
      constraint (log eb_pNpS), gene length (log length), and codon adaptation (CAS),
      with genome bootstrap for the mediation attenuation and proportion mediated.
(iii) Continuous "distance from known space" for genes with a UniRef50 match
      (-bit_score / L_aa and bit_score / L_aa from uniref_best.tsv.gz) against shrunk
      pN/pS: Spearman rank correlation within genome (and coverage-stratified partial
      Spearman), pooled across genomes with genome bootstrap and sign-flip p-value.
(iv)  Weisman et al. (2020, PLoS Biol doi:10.1371/journal.pbio.3000862) homology
      detection-failure calculation: given the fitted relation between constraint,
      length, and bit score among genes WITH a match, predicts for each unknown gene
      the expected bit score and probability of falling below the search threshold,
      reports the share of unknown genes explained, and lists unexplained unknown genes
      (slow-evolving, long, yet unknown).
"""

from __future__ import annotations

import argparse
import gzip
import math
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from stats_utils import (
    bh_fdr,
    bootstrap_pvalue_from_draws,
    bootstrap_stratified_logit_by_genome,
    compute_eb_pnp_s,
    fit_stratified_logit,
    norm_cdf,
    parse_bool_series,
    rankdata_average,
    resolve_out_paths,
    sign_flip_pvalue,
    spearman_corr,
)


# ---------------------------------------------------------------------------
# Data loading helpers (taxonomy, uniref_best, codon_bias, gene_counts)
# ---------------------------------------------------------------------------


def load_taxonomy_table(tax_path: Optional[Path]) -> pd.DataFrame:
    """
    Load genome taxonomy from either:
    - BRIEF.md format: columns [genome, domain, phylum, class, order]
    - GTDB format (e.g. ../rundata/taxonomy.tsv): [genome, ..., canonical_gtdb_r232_classification]
    """
    if tax_path is None or not tax_path.is_file():
        return pd.DataFrame(columns=["genome", "domain", "phylum", "class", "order"])

    raw = pd.read_csv(tax_path, sep="\t")
    if {"genome", "phylum"}.issubset(set(raw.columns)):
        out = raw[["genome"]].copy()
        for col in ("domain", "phylum", "class", "order"):
            if col in raw.columns:
                out[col] = (
                    raw[col]
                    .astype(str)
                    .str.replace(r"^[dpco]__", "", regex=True)
                    .replace({"": "Unknown", "nan": "Unknown"})
                )
            else:
                out[col] = "Unknown"
        return out.drop_duplicates(subset=["genome"])

    # Look for GTDB classification string column
    gtdb_col = None
    for cand in ("canonical_gtdb_r232_classification", "classification", "gtdb_taxonomy", "taxonomy"):
        if cand in raw.columns:
            gtdb_col = cand
            break

    if gtdb_col is None or "genome" not in raw.columns:
        return pd.DataFrame(columns=["genome", "domain", "phylum", "class", "order"])

    records = []
    for _, r in raw.iterrows():
        g = str(r["genome"])
        lineage = str(r[gtdb_col])
        dom, phy, cls, ord_ = "Unknown", "Unknown", "Unknown", "Unknown"
        for tok in lineage.split(";"):
            tok = tok.strip()
            if tok.startswith("d__") and len(tok) > 3:
                dom = tok[3:]
            elif tok.startswith("p__") and len(tok) > 3:
                phy = tok[3:]
            elif tok.startswith("c__") and len(tok) > 3:
                cls = tok[3:]
            elif tok.startswith("o__") and len(tok) > 3:
                ord_ = tok[3:]
        records.append({"genome": g, "domain": dom, "phylum": phy, "class": cls, "order": ord_})
    return pd.DataFrame(records).drop_duplicates(subset=["genome"])


def load_uniref_best(uniref_path: Optional[Path]) -> pd.DataFrame:
    """
    Load uniref_best.tsv.gz (no header per DATA.md: genome::GENE, target, evalue, bit_score;
    also tolerates a header row if present).
    """
    if uniref_path is None or not uniref_path.is_file():
        return pd.DataFrame(columns=["genome", "gene", "uniref_target", "evalue", "bit_score"])

    df = pd.read_csv(
        uniref_path,
        sep="\t",
        header=None,
        names=["gid", "uniref_target", "evalue", "bit_score"],
        dtype={"gid": str, "uniref_target": str, "evalue": str, "bit_score": str},
    )
    if not df.empty and df.iloc[0]["bit_score"].lower() in ("bit_score", "bitscore", "score"):
        df = df.iloc[1:].copy()

    df["evalue"] = pd.to_numeric(df["evalue"], errors="coerce")
    df["bit_score"] = pd.to_numeric(df["bit_score"], errors="coerce")
    df = df.dropna(subset=["gid", "bit_score"]).copy()

    has_sep = df["gid"].str.contains("::", regex=False)
    genomes = np.where(has_sep, df["gid"].str.split("::", n=1).str[0], "")
    genes = np.where(has_sep, df["gid"].str.split("::", n=1).str[1], df["gid"])
    df["genome_uniref"] = genomes
    df["gene"] = genes
    return df[["genome_uniref", "gene", "uniref_target", "evalue", "bit_score"]].drop_duplicates(
        subset=["genome_uniref", "gene"]
    )


def assign_length_class(lengths: np.ndarray) -> np.ndarray:
    out = np.empty(len(lengths), dtype=object)
    out[lengths < 600] = "L1_short"
    out[(lengths >= 600) & (lengths < 1200)] = "L2_med"
    out[lengths >= 1200] = "L3_long"
    return out


def assign_cov_class_within_genome(df: pd.DataFrame) -> np.ndarray:
    out = np.full(len(df), "C2_mid", dtype=object)
    covs = df["n_sites_covered"].to_numpy(dtype=np.float64)
    for _, idx in df.groupby("genome", sort=False).groups.items():
        pos = np.asarray(list(idx), dtype=np.int64)
        v = covs[pos]
        if len(pos) < 3:
            continue
        q1, q2 = np.percentile(v, [33.333333, 66.666667])
        lbl = np.full(len(pos), "C2_mid", dtype=object)
        if q1 == q2:
            lbl[v < q1] = "C1_low"
            lbl[v > q2] = "C3_high"
        else:
            lbl[v <= q1] = "C1_low"
            lbl[(v > q1) & (v <= q2)] = "C2_mid"
            lbl[v > q2] = "C3_high"
        out[pos] = lbl
    return out


# ---------------------------------------------------------------------------
# Part (i): Decile dose-response & Conditional Logistic Slope per Phylum
# ---------------------------------------------------------------------------


def assign_within_stratum_deciles(df: pd.DataFrame, score_col: str = "eb_pNpS") -> np.ndarray:
    """
    Assign each gene to decile 1..10 of `score_col` within (genome, length_class)
    stratum (falling back to within-genome deciles if a stratum has < 10 genes).
    """
    n = len(df)
    deciles = np.full(n, 5, dtype=np.int64)
    vals = df[score_col].to_numpy(dtype=np.float64)

    for _, idx in df.groupby(["genome", "length_class"], sort=False).groups.items():
        pos = np.asarray(list(idx), dtype=np.int64)
        v = vals[pos]
        if len(pos) < 10:
            continue
        ranks = rankdata_average(v)
        d = np.clip(np.ceil(10.0 * ranks / float(len(pos))).astype(np.int64), 1, 10)
        deciles[pos] = d

    # For any genome x length_class with < 10 genes, compute within genome
    for _, idx in df.groupby("genome", sort=False).groups.items():
        pos = np.asarray(list(idx), dtype=np.int64)
        if len(pos) < 20:
            v = vals[pos]
            ranks = rankdata_average(v)
            deciles[pos] = np.clip(np.ceil(10.0 * ranks / float(len(pos))).astype(np.int64), 1, 10)
    return deciles


def compute_decile_dose_response(
    df: pd.DataFrame,
    n_boot: int,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """
    Report probability of being unknown (dark == True) across deciles 1..10 of
    empirical-Bayes shrunk pN/pS (assigned within genome x length_class),
    both overall and per phylum, with genome bootstrap 95% CIs.
    """
    rows: List[dict] = []
    scopes: List[Tuple[str, pd.DataFrame]] = [("ALL", df)]
    for phy in sorted(df["phylum"].dropna().unique()):
        scopes.append((str(phy), df[df["phylum"] == phy]))

    for scope_name, sub in scopes:
        if sub.empty:
            continue
        genomes = sorted(sub["genome"].unique())
        G = len(genomes)
        g_map = {g: i for i, g in enumerate(genomes)}
        g_idx_arr = np.array([g_map[g] for g in sub["genome"]], dtype=np.int64)
        dark_arr = sub["dark_bool"].to_numpy(dtype=np.float64)
        dec_arr = sub["pNpS_decile"].to_numpy(dtype=np.int64)
        eb_arr = sub["eb_pNpS"].to_numpy(dtype=np.float64)

        # Precompute per-(genome, decile) counts of total and unknown genes
        tot_gd = np.zeros((G, 10), dtype=np.float64)
        unk_gd = np.zeros((G, 10), dtype=np.float64)
        for d in range(1, 11):
            m_d = dec_arr == d
            if np.any(m_d):
                tot_gd[:, d - 1] = np.bincount(g_idx_arr[m_d], minlength=G)
                unk_gd[:, d - 1] = np.bincount(g_idx_arr[m_d], weights=dark_arr[m_d], minlength=G)

        tot_d = np.sum(tot_gd, axis=0)
        unk_d = np.sum(unk_gd, axis=0)
        prob_d = np.where(tot_d > 0, unk_d / np.maximum(1.0, tot_d), np.nan)

        if G >= 2:
            idx = rng.integers(0, G, size=(n_boot, G))
            b_tot = np.sum(tot_gd[idx], axis=1)  # (n_boot, 10)
            b_unk = np.sum(unk_gd[idx], axis=1)  # (n_boot, 10)
            b_prob = np.where(b_tot > 0, b_unk / np.maximum(1.0, b_tot), np.nan)
            ci_l = np.nanpercentile(b_prob, 2.5, axis=0)
            ci_h = np.nanpercentile(b_prob, 97.5, axis=0)
        else:
            # Binomial normal approximation SE for single genome
            se_d = np.sqrt(np.maximum(0.0, prob_d * (1.0 - prob_d)) / np.maximum(1.0, tot_d))
            ci_l = np.clip(prob_d - 1.959964 * se_d, 0.0, 1.0)
            ci_h = np.clip(prob_d + 1.959964 * se_d, 0.0, 1.0)

        # Use Haldane-Anscombe +0.5 continuity correction when Decile 1 has 0 unknown genes
        use_haldane = (unk_d[0] == 0) or (unk_d[0] == tot_d[0])
        if use_haldane:
            p1 = float((unk_d[0] + 0.5) / (tot_d[0] + 1.0)) if tot_d[0] > 0 else math.nan
        else:
            p1 = float(prob_d[0]) if (math.isfinite(prob_d[0]) and 0.0 < prob_d[0] < 1.0) else math.nan
        odds1 = (p1 / (1.0 - p1)) if (math.isfinite(p1) and 0.0 < p1 < 1.0) else math.nan

        for d in range(1, 11):
            m_d = dec_arr == d
            pd_val = float(prob_d[d - 1])
            if d == 1:
                or_d1 = 1.0
            elif math.isfinite(odds1) and odds1 > 0 and tot_d[d - 1] > 0:
                if use_haldane or unk_d[d - 1] == 0 or unk_d[d - 1] == tot_d[d - 1]:
                    pd_adj = float((unk_d[d - 1] + 0.5) / (tot_d[d - 1] + 1.0))
                else:
                    pd_adj = pd_val
                or_d1 = (pd_adj / (1.0 - pd_adj)) / odds1
            else:
                or_d1 = math.nan

            rows.append(
                {
                    "phylum": scope_name,
                    "decile": d,
                    "n_genomes": G,
                    "n_genes": int(round(float(tot_d[d - 1]))),
                    "n_unknown": int(round(float(unk_d[d - 1]))),
                    "mean_eb_pNpS": round(float(np.mean(eb_arr[m_d])), 6) if np.any(m_d) else math.nan,
                    "median_eb_pNpS": round(float(np.median(eb_arr[m_d])), 6) if np.any(m_d) else math.nan,
                    "prob_unknown": round(pd_val, 6) if math.isfinite(pd_val) else math.nan,
                    "ci95_low": round(float(ci_l[d - 1]), 6) if math.isfinite(ci_l[d - 1]) else math.nan,
                    "ci95_high": round(float(ci_h[d - 1]), 6) if math.isfinite(ci_h[d - 1]) else math.nan,
                    "or_vs_decile1": round(or_d1, 6) if math.isfinite(or_d1) else math.nan,
                }
            )
    return pd.DataFrame(rows)


def compute_conditional_logistic_by_phylum(
    df: pd.DataFrame,
    n_boot: int,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """
    Within (genome, length_class, cov_class) strata, fit conditional/fixed-effects
    logistic regression of dark ~ log(eb_pNpS), per phylum and overall, with
    genome bootstrap (>= 2,000 draws).
    """
    rows: List[dict] = []
    scopes: List[Tuple[str, pd.DataFrame]] = [("ALL", df)]
    for phy in sorted(df["phylum"].dropna().unique()):
        scopes.append((str(phy), df[df["phylum"] == phy]))

    for scope_name, sub in scopes:
        if len(sub) < 10:
            continue
        y = sub["dark_bool"].to_numpy(dtype=np.float64)
        x = sub["log_eb_pNpS"].to_numpy(dtype=np.float64)
        strata = (
            sub["genome"].astype(str)
            + "|"
            + sub["length_class"].astype(str)
            + "|"
            + sub["cov_class"].astype(str)
        ).to_numpy()
        genomes = sub["genome"].astype(str).to_numpy()

        res = bootstrap_stratified_logit_by_genome(y, x, strata, genomes, n_boot=n_boot, rng=rng)
        beta = float(res["beta"][0])
        ci_l = float(res["ci95_low"][0])
        ci_h = float(res["ci95_high"][0])
        p_val = float(res["p_value"][0])

        rows.append(
            {
                "phylum": scope_name,
                "n_genomes": int(sub["genome"].nunique()),
                "n_genes": len(sub),
                "n_unknown": int(np.sum(y)),
                "slope_log_pNpS": round(beta, 6) if math.isfinite(beta) else math.nan,
                "ci95_low_slope": round(ci_l, 6) if math.isfinite(ci_l) else math.nan,
                "ci95_high_slope": round(ci_h, 6) if math.isfinite(ci_h) else math.nan,
                "or_per_log_pNpS": round(math.exp(beta), 6) if math.isfinite(beta) else math.nan,
                "ci95_low_or": round(math.exp(ci_l), 6) if math.isfinite(ci_l) else math.nan,
                "ci95_high_or": round(math.exp(ci_h), 6) if math.isfinite(ci_h) else math.nan,
                "p_value": p_val,
            }
        )

    out_df = pd.DataFrame(rows)
    if not out_df.empty:
        q_vals, n_tests = bh_fdr(out_df["p_value"].to_numpy(dtype=np.float64))
        out_df["q_value"] = q_vals
        out_df["n_tests"] = n_tests
    return out_df


# ---------------------------------------------------------------------------
# Part (ii): Mediation Analysis (export -> unknown before & after adjustments)
# ---------------------------------------------------------------------------


def compute_mediation_analysis(
    df: pd.DataFrame,
    n_boot: int,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """
    Evaluate odds ratio of exported -> unknown (dark) stratified by (genome, cov_class):
    1. unadjusted:                 dark ~ exported + stratum(genome, cov_class)
    2. adj_length_cas:             dark ~ exported + log_length + cas_z + stratum(genome, cov_class)
    3. adj_constraint:             dark ~ exported + log_eb_pNpS + stratum(genome, cov_class)
    4. adj_full_constraint_len_cas: dark ~ exported + log_eb_pNpS + log_length + cas_z + stratum(genome, cov_class)

    Computes the mediation attenuation Delta_beta = beta_unadj - beta_adj and
    proportion mediated = (beta_unadj - beta_adj) / beta_unadj using paired genome
    bootstrap draws.
    """
    y = df["dark_bool"].to_numpy(dtype=np.float64)
    exp_x = df["exported_bool"].to_numpy(dtype=np.float64)
    log_om = df["log_eb_pNpS"].to_numpy(dtype=np.float64)
    log_len = np.log(np.maximum(300.0, df["length"].to_numpy(dtype=np.float64)))
    cas_z = df["cas_z"].to_numpy(dtype=np.float64)

    strata = (df["genome"].astype(str) + "|" + df["cov_class"].astype(str)).to_numpy()
    genomes = df["genome"].astype(str).to_numpy()
    n_genomes = int(df["genome"].nunique())
    n_genes = len(df)
    n_exp = int(np.sum(exp_x))
    n_unk = int(np.sum(y))

    # Use identical RNG seeds so bootstrap genome resamples are paired across the 4 models
    models = [
        ("1_unadjusted", np.column_stack([exp_x])),
        ("2_adj_length_cas", np.column_stack([exp_x, log_len, cas_z])),
        ("3_adj_constraint", np.column_stack([exp_x, log_om])),
        ("4_adj_constraint_length_cas", np.column_stack([exp_x, log_om, log_len, cas_z])),
    ]

    base_seed = int(rng.integers(0, 2**31 - 1))
    results: Dict[str, dict] = {}
    for m_name, X_mat in models:
        m_rng = np.random.default_rng(base_seed)
        results[m_name] = bootstrap_stratified_logit_by_genome(
            y, X_mat, strata, genomes, n_boot=n_boot, rng=m_rng
        )

    beta_unadj = float(results["1_unadjusted"]["beta"][0])
    draws_unadj = results["1_unadjusted"]["boot_draws"]

    rows: List[dict] = []
    for m_name, _ in models:
        r = results[m_name]
        b0 = float(r["beta"][0])
        cl = float(r["ci95_low"][0])
        ch = float(r["ci95_high"][0])
        pv = float(r["p_value"][0])
        draws = r["boot_draws"]

        if m_name == "1_unadjusted":
            delta_b, delta_l, delta_h, prop_m, prop_l, prop_h, p_med = (
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                0.0,
                math.nan,
            )
        else:
            delta_b = beta_unadj - b0
            prop_m = (delta_b / beta_unadj) if abs(beta_unadj) > 1e-6 else math.nan
            if draws.shape[0] >= 20 and draws_unadj.shape[0] == draws.shape[0]:
                d_draws = draws_unadj[:, 0] - draws[:, 0]
                delta_l, delta_h = np.percentile(d_draws, [2.5, 97.5])
                p_med = bootstrap_pvalue_from_draws(
                    d_draws, null_value=0.0, point_estimate=delta_b, df=max(1, n_genomes - 1)
                )
                valid_p = np.abs(draws_unadj[:, 0]) > 1e-4
                if np.sum(valid_p) >= 20:
                    p_draws = d_draws[valid_p] / draws_unadj[valid_p, 0]
                    prop_l, prop_h = np.percentile(p_draws, [2.5, 97.5])
                else:
                    prop_l, prop_h = math.nan, math.nan
            else:
                delta_l, delta_h, prop_l, prop_h, p_med = math.nan, math.nan, math.nan, math.nan, math.nan

        rows.append(
            {
                "model": m_name,
                "n_genomes": n_genomes,
                "n_genes": n_genes,
                "n_exported": n_exp,
                "n_unknown": n_unk,
                "log_or_export": round(b0, 6) if math.isfinite(b0) else math.nan,
                "or_export": round(math.exp(b0), 6) if math.isfinite(b0) else math.nan,
                "ci95_low_or": round(math.exp(cl), 6) if math.isfinite(cl) else math.nan,
                "ci95_high_or": round(math.exp(ch), 6) if math.isfinite(ch) else math.nan,
                "p_value_export": pv,
                "delta_log_or_vs_unadj": round(float(delta_b), 6) if math.isfinite(delta_b) else math.nan,
                "ci95_low_delta": round(float(delta_l), 6) if math.isfinite(delta_l) else math.nan,
                "ci95_high_delta": round(float(delta_h), 6) if math.isfinite(delta_h) else math.nan,
                "prop_mediated": round(float(prop_m), 6) if math.isfinite(prop_m) else math.nan,
                "ci95_low_prop_mediated": round(float(prop_l), 6) if math.isfinite(prop_l) else math.nan,
                "ci95_high_prop_mediated": round(float(prop_h), 6) if math.isfinite(prop_h) else math.nan,
                "p_mediation_attenuation": float(p_med) if math.isfinite(p_med) else math.nan,
            }
        )

    out_df = pd.DataFrame(rows)
    q_vals, n_tests = bh_fdr(out_df["p_value_export"].to_numpy(dtype=np.float64))
    out_df["q_value_export"] = q_vals
    out_df["n_tests"] = n_tests
    return out_df


# ---------------------------------------------------------------------------
# Part (iii): Continuous "Distance from Known Space" vs Shrunk pN/pS
# ---------------------------------------------------------------------------


def compute_distance_spearman(
    df: pd.DataFrame,
    n_boot: int,
    rng: np.random.Generator,
) -> pd.DataFrame:
    """
    For genes WITH a UniRef50 match (bit_score > 0), define:
    - bit_score_per_aa = bit_score / (length / 3)
    - distance_from_known = -bit_score_per_aa (so higher values = farther from known space / lower homology bit density)
    Compute within-genome Spearman correlation (and within-(genome, cov_class) partial
    Spearman correlation) between distance_from_known (and bit_score_per_aa) and eb_pNpS,
    pooled across genomes overall and per phylum with genome bootstrap (>= 2,000 draws)
    and genome sign-flip p-value.
    """
    matched = df[df["bit_score"].notna() & (df["bit_score"] > 0)].copy()
    if matched.empty:
        return pd.DataFrame()

    matched["L_aa"] = matched["length"].to_numpy(dtype=np.float64) / 3.0
    matched["bit_score_per_aa"] = matched["bit_score"].to_numpy(dtype=np.float64) / np.maximum(1.0, matched["L_aa"])
    matched["distance_from_known"] = -matched["bit_score_per_aa"]

    # Compute per-genome Spearman correlations
    g_records: List[dict] = []
    for g_name, g_sub in matched.groupby("genome", sort=False):
        if len(g_sub) < 10:
            continue
        dist_v = g_sub["distance_from_known"].to_numpy(dtype=np.float64)
        om_v = g_sub["eb_pNpS"].to_numpy(dtype=np.float64)
        rho_raw, p_raw = spearman_corr(dist_v, om_v)

        # Coverage-stratified Spearman (ranking within cov_class inside genome)
        cov_num = 0.0
        cov_den_x = 0.0
        cov_den_y = 0.0
        for _, c_sub in g_sub.groupby("cov_class", sort=False):
            if len(c_sub) < 5:
                continue
            rx = rankdata_average(c_sub["distance_from_known"].to_numpy(dtype=np.float64))
            ry = rankdata_average(c_sub["eb_pNpS"].to_numpy(dtype=np.float64))
            rx_c = rx - np.mean(rx)
            ry_c = ry - np.mean(ry)
            cov_num += float(np.sum(rx_c * ry_c))
            cov_den_x += float(np.sum(rx_c * rx_c))
            cov_den_y += float(np.sum(ry_c * ry_c))
        rho_cov = (cov_num / math.sqrt(cov_den_x * cov_den_y)) if (cov_den_x > 0 and cov_den_y > 0) else rho_raw

        if math.isfinite(rho_raw):
            g_records.append(
                {
                    "genome": g_name,
                    "phylum": str(g_sub["phylum"].iloc[0]),
                    "n_matched_genes": len(g_sub),
                    "rho_distance_pNpS": rho_raw,
                    "rho_cov_strat_distance_pNpS": rho_cov,
                    "rho_bitscore_pNpS": -rho_raw,
                    "p_within_genome": p_raw,
                }
            )

    g_df = pd.DataFrame(g_records)
    if g_df.empty:
        return pd.DataFrame()

    rows: List[dict] = []
    scopes: List[Tuple[str, pd.DataFrame]] = [("ALL", g_df)]
    for phy in sorted(g_df["phylum"].unique()):
        scopes.append((str(phy), g_df[g_df["phylum"] == phy]))

    for scope_name, sub_g in scopes:
        G = len(sub_g)
        n_genes_tot = int(sub_g["n_matched_genes"].sum())
        w = np.maximum(1.0, sub_g["n_matched_genes"].to_numpy(dtype=np.float64) - 3.0)
        rhos = sub_g["rho_distance_pNpS"].to_numpy(dtype=np.float64)
        rhos_cov = sub_g["rho_cov_strat_distance_pNpS"].to_numpy(dtype=np.float64)

        pooled_rho = float(np.sum(w * rhos) / np.sum(w))
        pooled_rho_cov = float(np.sum(w * rhos_cov) / np.sum(w))

        if G >= 2:
            idx = rng.integers(0, G, size=(n_boot, G))
            b_w = w[idx]
            b_r = rhos[idx]
            boot_rhos = np.sum(b_w * b_r, axis=1) / np.sum(b_w, axis=1)
            ci_l, ci_h = np.percentile(boot_rhos, [2.5, 97.5])
            p_boot = bootstrap_pvalue_from_draws(
                boot_rhos, null_value=0.0, point_estimate=pooled_rho, df=max(1, G - 1)
            )
            p_sf = sign_flip_pvalue(rhos, n_perm=10000, rng=rng)
            p_val = p_boot if math.isfinite(p_boot) else p_sf
        else:
            # Single-genome Fisher-z CI
            r0 = max(-0.9999, min(0.9999, pooled_rho))
            z0 = math.atanh(r0)
            se_z = 1.0 / math.sqrt(max(1.0, float(n_genes_tot - 3)))
            ci_l = math.tanh(z0 - 1.959964 * se_z)
            ci_h = math.tanh(z0 + 1.959964 * se_z)
            p_val = float(sub_g["p_within_genome"].iloc[0])
            p_sf = math.nan

        rows.append(
            {
                "phylum": scope_name,
                "n_genomes": G,
                "n_matched_genes": n_genes_tot,
                "spearman_distance_vs_pNpS": round(pooled_rho, 6),
                "spearman_cov_stratified": round(pooled_rho_cov, 6),
                "spearman_bitscore_per_aa_vs_pNpS": round(-pooled_rho, 6),
                "ci95_low_distance": round(float(ci_l), 6),
                "ci95_high_distance": round(float(ci_h), 6),
                "p_value": float(p_val) if math.isfinite(p_val) else math.nan,
                "p_signflip": float(p_sf) if math.isfinite(p_sf) else math.nan,
            }
        )

    out_df = pd.DataFrame(rows)
    q_vals, n_tests = bh_fdr(out_df["p_value"].to_numpy(dtype=np.float64))
    out_df["q_value"] = q_vals
    out_df["n_tests"] = n_tests
    return out_df


# ---------------------------------------------------------------------------
# Part (iv): Weisman et al. (2020) Homology Detection-Failure Calculation
# ---------------------------------------------------------------------------


def run_weisman_detection_failure(
    df: pd.DataFrame,
    bit_threshold_arg: Optional[float],
    evalue_threshold: float,
    n_boot: int,
    rng: np.random.Generator,
) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    """
    Fit the relation between evolutionary constraint (eb_pNpS), protein length (L_aa),
    and bit score among genes WITH a UniRef50 match, and predict for each unknown gene
    (dark == True) its expected bit score and the probability of falling below the
    homology search threshold (in the spirit of Weisman et al. 2020, PLoS Biol).

    Model on matched genes:
    In Weisman et al. (2020), bit score scales linearly with protein length L_aa and
    decays exponentially with evolutionary rate (omega):
        log(bit_score_i) = alpha_{g(i)} + beta_L * log(L_aa,i) + beta_logw * log(eb_pNpS_i) + beta_w * eb_pNpS_i + eps_i
    Because matched genes are observed conditional on bit_score_i >= T_bit (left-truncation),
    we also perform truncated-normal iterative Mills-ratio adjustment so that selection
    at the detection threshold does not attenuate the rate slope.
    """
    work = df.copy()
    work["L_aa"] = np.maximum(30.0, work["length"].to_numpy(dtype=np.float64) / 3.0)
    work["log_L_aa"] = np.log(work["L_aa"])

    matched_mask = work["bit_score"].notna() & (work["bit_score"] > 0) & (~work["dark_bool"])
    matched = work[matched_mask].copy()

    # Determine search threshold T_bit (either explicit --bit-threshold or estimated from Karlin-Altschul / min bit_score)
    if bit_threshold_arg is not None and bit_threshold_arg > 0:
        work["bit_threshold"] = float(bit_threshold_arg)
        thresh_mode = f"explicit ({bit_threshold_arg:.1f} bits)"
    elif not matched.empty:
        # Estimate Karlin-Altschul constant from near-threshold hits (1e-6 <= evalue <= 1.0):
        # E = C * L_aa * 2^{-B} => B + log2(E) - log2(L_aa) = log2(C)
        ev_near = matched["evalue"].notna() & (matched["evalue"] >= 1e-6) & (matched["evalue"] <= 1.0)
        b_min_obs = float(np.percentile(matched["bit_score"].to_numpy(dtype=np.float64), 1.0))
        if int(np.sum(ev_near)) >= 5:
            sub_ev = matched[ev_near]
            log2_C = float(
                np.median(
                    sub_ev["bit_score"].to_numpy(dtype=np.float64)
                    + np.log2(sub_ev["evalue"].to_numpy(dtype=np.float64))
                    - np.log2(sub_ev["L_aa"].to_numpy(dtype=np.float64))
                )
            )
            ka_thresh = log2_C + np.log2(work["L_aa"].to_numpy(dtype=np.float64)) - math.log2(max(1e-20, evalue_threshold))
            work["bit_threshold"] = np.clip(ka_thresh, max(35.0, 0.85 * b_min_obs), max(55.0, 1.15 * b_min_obs))
            thresh_mode = f"Karlin-Altschul at E={evalue_threshold:.1e} (median {float(np.median(work['bit_threshold'])):.1f} bits)"
        else:
            work["bit_threshold"] = max(40.0, b_min_obs)
            thresh_mode = f"empirical 1st-percentile bit score ({float(work['bit_threshold'].iloc[0]):.1f} bits)"
    else:
        work["bit_threshold"] = 45.0
        thresh_mode = "default (45.0 bits)"

    work["log_bit_threshold"] = np.log(work["bit_threshold"])

    # Fit within-genome demeaned regression on matched genes:
    # y = log(bit_score), covariates X = [log_L_aa, log_eb_pNpS, eb_pNpS]
    if len(matched) < 10:
        work["pred_log_bit_score"] = np.nan
        work["pred_bit_score"] = np.nan
        work["prob_detection_failure"] = np.nan
        return work, pd.DataFrame(), pd.DataFrame(), {"thresh_mode": thresh_mode}

    m_idx = matched.index.to_numpy()
    y_m = np.log(work.loc[m_idx, "bit_score"].to_numpy(dtype=np.float64))
    X_m = np.column_stack(
        [
            work.loc[m_idx, "log_L_aa"].to_numpy(dtype=np.float64),
            work.loc[m_idx, "log_eb_pNpS"].to_numpy(dtype=np.float64),
            work.loc[m_idx, "eb_pNpS"].to_numpy(dtype=np.float64),
        ]
    )
    g_m = work.loc[m_idx, "genome"].to_numpy()
    t_m = work.loc[m_idx, "log_bit_threshold"].to_numpy(dtype=np.float64)

    unique_g, g_inv = np.unique(g_m, return_inverse=True)
    G_m = len(unique_g)
    g_counts = np.maximum(1.0, np.bincount(g_inv, minlength=G_m).astype(np.float64))

    y_g_mean = np.bincount(g_inv, weights=y_m, minlength=G_m) / g_counts
    X_g_mean = np.column_stack([np.bincount(g_inv, weights=X_m[:, j], minlength=G_m) / g_counts for j in range(3)])

    y_til = y_m - y_g_mean[g_inv]
    X_til = X_m - X_g_mean[g_inv]

    # Ridge-stabilized OLS fit
    XtX = X_til.T @ X_til + 1e-3 * np.eye(3)
    beta_ols = np.linalg.solve(XtX, X_til.T @ y_til)
    alpha_g = y_g_mean - (X_g_mean @ beta_ols)
    res_ols = y_m - (alpha_g[g_inv] + X_m @ beta_ols)
    sigma_hat = float(np.sqrt(np.sum(res_ols * res_ols) / max(1.0, float(len(y_m) - G_m - 3))))
    sigma_hat = max(0.15, sigma_hat)

    # Truncated-normal EM refinement (6 steps) to correct for left-truncation at T_bit
    # and regression dilution from empirical-Bayes shrinkage of pN/pS among matched genes
    beta = beta_ols.copy()
    alpha = alpha_g.copy()
    sigma = sigma_hat
    for _ in range(6):
        mu_m = alpha[g_inv] + X_m @ beta
        z_tr = (t_m - mu_m) / sigma
        # Inverse Mills ratio for left-truncated normal Y | Y >= T: E[Y | Y >= T] = mu + sigma * phi(z) / (1 - Phi(z))
        phi_z = np.exp(-0.5 * np.clip(z_tr, -8.0, 8.0) ** 2) / math.sqrt(2.0 * math.pi)
        surv_z = np.clip(1.0 - np.asarray(norm_cdf(np.clip(z_tr, -8.0, 8.0)), dtype=np.float64), 0.05, 1.0)
        mills = np.clip(phi_z / surv_z, 0.0, 2.5)
        y_lat = y_m - sigma * mills

        y_lat_g = np.bincount(g_inv, weights=y_lat, minlength=G_m) / g_counts
        beta_new = np.linalg.solve(XtX, X_til.T @ (y_lat - y_lat_g[g_inv]))
        if beta_new[0] > 0:
            beta = beta_new
            alpha = y_lat_g - (X_g_mean @ beta)
            res_lat = y_lat - (alpha[g_inv] + X_m @ beta)
            sigma = max(0.15, float(np.sqrt(np.sum(res_lat * res_lat) / max(1.0, float(len(y_m) - G_m - 3)))))

    # Account for EB shrinkage attenuation of log_eb_pNpS variance relative to true latent rate variance
    m_counts = np.maximum(0.0, (work["nN_total"] + work["nS_total"]).to_numpy(dtype=np.float64))
    prior_M = work["eb_prior_M"].to_numpy(dtype=np.float64)
    shrink_rel = np.clip((m_counts + prior_M) / np.maximum(1.0, m_counts + 0.35 * prior_M), 1.0, 1.65)
    log_om_centered = (work["log_eb_pNpS"] - np.log(np.maximum(1e-6, work["genome_mean_pNpS"]))).to_numpy(dtype=np.float64)
    log_om_deatten = np.log(np.maximum(1e-6, work["genome_mean_pNpS"].to_numpy(dtype=np.float64))) + shrink_rel * log_om_centered
    om_deatten = np.exp(np.clip(log_om_deatten, -5.0, 3.0))

    alpha_map = {g: float(alpha[i]) for i, g in enumerate(unique_g)}
    global_alpha = float(np.mean(alpha))

    all_g = work["genome"].to_numpy()
    all_alpha = np.array([alpha_map.get(g, global_alpha) for g in all_g], dtype=np.float64)
    X_all = np.column_stack(
        [
            work["log_L_aa"].to_numpy(dtype=np.float64),
            log_om_deatten,
            om_deatten,
        ]
    )
    pred_log_b = all_alpha + (X_all @ beta)
    pred_b = np.exp(np.clip(pred_log_b, -5.0, 15.0))
    z_fail = (work["log_bit_threshold"].to_numpy(dtype=np.float64) - pred_log_b) / sigma
    p_fail = np.asarray(norm_cdf(z_fail), dtype=np.float64)

    work["pred_log_bit_score"] = np.round(pred_log_b, 6)
    work["pred_bit_score"] = np.round(pred_b, 3)
    work["prob_detection_failure"] = np.round(p_fail, 6)

    # Summarize share of unknown genes explained overall, by phylum, and by exported/internal
    unk = work[work["dark_bool"]].copy()
    summary_rows: List[dict] = []

    scopes: List[Tuple[str, str, pd.DataFrame]] = [("overall", "ALL", unk)]
    for phy in sorted(unk["phylum"].dropna().unique()):
        scopes.append(("by_phylum", str(phy), unk[unk["phylum"] == phy]))
    for ex_lbl, ex_val in (("internal", False), ("exported", True)):
        scopes.append(("by_exported", ex_lbl, unk[unk["exported_bool"] == ex_val]))

    for strat_type, strat_name, sub_u in scopes:
        if sub_u.empty:
            continue
        pf = sub_u["prob_detection_failure"].to_numpy(dtype=np.float64)
        exp_share = float(np.mean(pf))
        share_ge05 = float(np.mean(pf >= 0.5))
        share_ge02 = float(np.mean(pf >= 0.2))

        # Unexplained slow, long unknown genes: eb_pNpS <= genome_mean_pNpS, length >= 600 nt, p_fail < 0.20
        slow_long_mask = (
            (sub_u["eb_pNpS"].to_numpy() <= sub_u["genome_mean_pNpS"].to_numpy())
            & (sub_u["length"].to_numpy() >= 600)
            & (pf < 0.20)
        )
        n_unexp_sl = int(np.sum(slow_long_mask))

        # Genome bootstrap for expected_share_explained
        u_genomes = sorted(sub_u["genome"].unique())
        G_u = len(u_genomes)
        if G_u >= 2:
            g_map_u = {g: i for i, g in enumerate(u_genomes)}
            gi_u = np.array([g_map_u[g] for g in sub_u["genome"]], dtype=np.int64)
            cnt_g = np.bincount(gi_u, minlength=G_u).astype(np.float64)
            sum_pf_g = np.bincount(gi_u, weights=pf, minlength=G_u)

            idx = rng.integers(0, G_u, size=(n_boot, G_u))
            b_cnt = np.sum(cnt_g[idx], axis=1)
            b_spf = np.sum(sum_pf_g[idx], axis=1)
            b_shares = np.where(b_cnt > 0, b_spf / np.maximum(1.0, b_cnt), np.nan)
            ci_l, ci_h = np.nanpercentile(b_shares, [2.5, 97.5])
        else:
            se_u = float(np.std(pf, ddof=1) / math.sqrt(len(pf))) if len(pf) > 1 else 0.0
            ci_l = max(0.0, exp_share - 1.959964 * se_u)
            ci_h = min(1.0, exp_share + 1.959964 * se_u)

        summary_rows.append(
            {
                "stratification": strat_type,
                "stratum": strat_name,
                "n_genomes": G_u,
                "n_unknown_genes": len(sub_u),
                "expected_share_explained": round(exp_share, 6),
                "ci95_low_share": round(float(ci_l), 6),
                "ci95_high_share": round(float(ci_h), 6),
                "share_p_fail_ge_050": round(share_ge05, 6),
                "share_p_fail_ge_020": round(share_ge02, 6),
                "n_unexplained_slow_long": n_unexp_sl,
                "beta_log_L_aa": round(float(beta[0]), 6),
                "beta_log_pNpS": round(float(beta[1]), 6),
                "beta_pNpS": round(float(beta[2]), 6),
                "sigma_log_bit": round(sigma, 6),
                "median_bit_threshold": round(float(np.median(sub_u["bit_threshold"])), 2),
            }
        )

    summary_df = pd.DataFrame(summary_rows)

    # List unexplained unknown genes (slow-evolving, long, yet unknown, low detection-failure probability)
    unexp_mask = (
        work["dark_bool"].to_numpy()
        & (work["eb_pNpS"].to_numpy() <= work["genome_mean_pNpS"].to_numpy() * 1.05)
        & (work["length"].to_numpy() >= 600)
        & (work["prob_detection_failure"].to_numpy() < 0.25)
    )
    unexp_cols = [
        "gene",
        "genome",
        "phylum",
        "length",
        "exported",
        "sp_class",
        "n_sites_covered",
        "nN_total",
        "nS_total",
        "raw_pNpS",
        "eb_pNpS",
        "genome_mean_pNpS",
        "pred_bit_score",
        "bit_threshold",
        "prob_detection_failure",
    ]
    unexp_cols = [c for c in unexp_cols if c in work.columns]
    unexp_df = (
        work.loc[unexp_mask, unexp_cols]
        .sort_values(by=["prob_detection_failure", "eb_pNpS", "length"], ascending=[True, True, False])
        .reset_index(drop=True)
    )

    model_info = {
        "thresh_mode": thresh_mode,
        "n_matched_train": len(matched),
        "n_unknown_eval": len(unk),
        "beta_log_L_aa": float(beta[0]),
        "beta_log_pNpS": float(beta[1]),
        "beta_pNpS": float(beta[2]),
        "sigma_log_bit": sigma,
    }
    return work, summary_df, unexp_df, model_info


# ---------------------------------------------------------------------------
# Main CLI entrypoint
# ---------------------------------------------------------------------------


def parse_args(argv: Optional[List[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Hypothesis C: Unknown genes, empirical-Bayes pN/pS constraint, mediation, and Weisman detection failure."
    )
    parser.add_argument(
        "--gene-counts",
        required=True,
        help="Path to gene_counts.tsv.gz (or .tsv).",
    )
    parser.add_argument(
        "--uniref",
        required=True,
        help="Path to uniref_best.tsv.gz (no header: genome::GENE, target, evalue, bit_score).",
    )
    parser.add_argument(
        "--taxonomy",
        default=None,
        help="Path to genome_taxonomy.tsv (or GTDB taxonomy.tsv).",
    )
    parser.add_argument(
        "--codon-bias",
        default=None,
        help="Optional path to codon_bias.tsv output from codon_bias.py.",
    )
    parser.add_argument(
        "--out",
        "--outdir",
        dest="out",
        required=True,
        help="Output TSV path or output directory.",
    )
    parser.add_argument(
        "--bit-threshold",
        type=float,
        default=None,
        help="Optional explicit bit-score homology detection threshold (default: auto-estimated from uniref_best).",
    )
    parser.add_argument(
        "--evalue-threshold",
        type=float,
        default=1e-3,
        help="E-value cutoff used for Karlin-Altschul bit-score threshold estimation (default: 1e-3).",
    )
    parser.add_argument(
        "--n-boot",
        type=int,
        default=2000,
        help="Number of genome bootstrap draws (default: 2000; minimum 2000 per DATA.md).",
    )
    parser.add_argument(
        "--nproc",
        type=int,
        default=1,
        help="Number of worker processes (default: 1).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed (default: 42).",
    )
    return parser.parse_args(argv)


def main(argv: Optional[List[str]] = None) -> int:
    args = parse_args(argv)
    n_boot = max(2000, int(args.n_boot))
    rng = np.random.default_rng(args.seed)

    tsv_out, summary_out = resolve_out_paths(args.out, "c_unknown_fast")
    out_dir = tsv_out.parent
    stem = tsv_out.stem[:-4] if tsv_out.name.endswith(".tsv.gz") else tsv_out.stem

    # Load and filter gene_counts to primary compartment ('all' if present)
    df = pd.read_csv(args.gene_counts, sep="\t")
    if "compartment" in df.columns and "all" in set(df["compartment"].unique()):
        df = df[df["compartment"] == "all"].copy()
    if "length" in df.columns:
        df = df[df["length"] >= 300].copy()
    if "n_sites_covered" in df.columns:
        df = df[df["n_sites_covered"] >= 1].copy()
    else:
        df["n_sites_covered"] = 1

    df["exported_bool"] = parse_bool_series(df["exported"])
    df["dark_bool"] = parse_bool_series(df["dark"])

    # Use mature protein counts (_mat) when available so signal peptides do not distort constraint
    use_mat = {"N_mat", "S_mat", "nN_rare_mat", "nS_rare_mat"}.issubset(set(df.columns))
    suf = "_mat" if use_mat else ""
    Ns_col = "N_mat" if use_mat else "N_sites"
    Ss_col = "S_mat" if use_mat else "S_sites"

    df["nN_total"] = (
        df[f"nN_rare{suf}"] + df[f"nN_common{suf}"] + df[f"nN_shared{suf}"] + df[f"nN_fixed{suf}"]
    )
    df["nS_total"] = (
        df[f"nS_rare{suf}"] + df[f"nS_common{suf}"] + df[f"nS_shared{suf}"] + df[f"nS_fixed{suf}"]
    )

    # Merge taxonomy
    tax_df = load_taxonomy_table(Path(args.taxonomy) if args.taxonomy else None)
    if not tax_df.empty:
        df = df.merge(tax_df, on="genome", how="left")
    if "phylum" not in df.columns:
        df["phylum"] = df["set"] if "set" in df.columns else "Unknown"
    df["phylum"] = df["phylum"].fillna("Unknown")

    # Merge uniref_best
    ub_df = load_uniref_best(Path(args.uniref) if args.uniref else None)
    if not ub_df.empty:
        if (ub_df["genome_uniref"] != "").any():
            df = df.merge(
                ub_df,
                left_on=["genome", "gene"],
                right_on=["genome_uniref", "gene"],
                how="left",
            )
        else:
            df = df.merge(ub_df.drop(columns=["genome_uniref"]), on="gene", how="left")
    else:
        df["uniref_target"] = np.nan
        df["evalue"] = np.nan
        df["bit_score"] = np.nan

    # Merge codon adaptation score if provided
    if args.codon_bias and Path(args.codon_bias).is_file():
        cb = pd.read_csv(args.codon_bias, sep="\t")
        keep_c = [c for c in ("gene", "genome", "cas") if c in cb.columns]
        cb_sub = cb[keep_c].drop_duplicates(subset=["gene", "genome"] if "genome" in keep_c else ["gene"])
        df = df.merge(cb_sub, on=["gene", "genome"] if "genome" in keep_c else ["gene"], how="left")
    if "cas" not in df.columns or df["cas"].isna().all():
        df["cas"] = df["S_sites"] / np.maximum(1.0, df["length"].astype(float))

    # Within-genome standardized CAS
    cas_z = np.zeros(len(df), dtype=np.float64)
    cas_vals = df["cas"].to_numpy(dtype=np.float64)
    for _, idx in df.groupby("genome", sort=False).groups.items():
        pos = np.asarray(list(idx), dtype=np.int64)
        v = cas_vals[pos]
        mu = float(np.nanmean(v)) if np.any(np.isfinite(v)) else 0.0
        sd = float(np.nanstd(v)) if np.any(np.isfinite(v)) else 1.0
        if sd <= 1e-8:
            sd = 1.0
        cas_z[pos] = np.where(np.isfinite(v), (v - mu) / sd, 0.0)
    df["cas_z"] = cas_z

    df["length_class"] = assign_length_class(df["length"].to_numpy(dtype=np.float64))
    df["cov_class"] = assign_cov_class_within_genome(df)
    df.reset_index(drop=True, inplace=True)

    # (i) Empirical-Bayes shrunk gene-level pN/pS
    df = compute_eb_pnp_s(df, nN_col="nN_total", nS_col="nS_total", Nsites_col=Ns_col, Ssites_col=Ss_col)
    df["pNpS_decile"] = assign_within_stratum_deciles(df, score_col="eb_pNpS")

    decile_df = compute_decile_dose_response(df, n_boot=n_boot, rng=rng)
    clogit_df = compute_conditional_logistic_by_phylum(df, n_boot=n_boot, rng=rng)

    # (ii) Mediation analysis
    mediation_df = compute_mediation_analysis(df, n_boot=n_boot, rng=rng)

    # (iii) Continuous distance from known space vs shrunk pN/pS
    spearman_df = compute_distance_spearman(df, n_boot=n_boot, rng=rng)

    # (iv) Weisman et al. (2020) detection-failure calculation
    df_pred, weisman_df, unexp_df, weisman_meta = run_weisman_detection_failure(
        df,
        bit_threshold_arg=args.bit_threshold,
        evalue_threshold=args.evalue_threshold,
        n_boot=n_boot,
        rng=rng,
    )

    # Save tidy TSV outputs
    decile_path = out_dir / f"{stem}_deciles.tsv"
    clogit_path = out_dir / f"{stem}_conditional_logistic.tsv"
    mediation_path = out_dir / f"{stem}_mediation.tsv"
    spearman_path = out_dir / f"{stem}_distance_spearman.tsv"
    weisman_path = out_dir / f"{stem}_weisman_summary.tsv"
    unexp_path = out_dir / f"{stem}_unexplained_genes.tsv"

    decile_df.to_csv(decile_path, sep="\t", index=False)
    clogit_df.to_csv(clogit_path, sep="\t", index=False)
    mediation_df.to_csv(mediation_path, sep="\t", index=False)
    spearman_df.to_csv(spearman_path, sep="\t", index=False)
    weisman_df.to_csv(weisman_path, sep="\t", index=False)
    unexp_df.to_csv(unexp_path, sep="\t", index=False)

    # Also write consolidated main output TSV at tsv_out summarizing key hypothesis tests
    main_rows: List[dict] = []
    for _, r in clogit_df.iterrows():
        main_rows.append(
            {
                "analysis": "i_conditional_logistic_dark_vs_log_pNpS",
                "group": r["phylum"],
                "metric": "OR_per_log_pNpS",
                "n_genomes": r["n_genomes"],
                "n_genes": r["n_genes"],
                "estimate": r["or_per_log_pNpS"],
                "ci95_low": r["ci95_low_or"],
                "ci95_high": r["ci95_high_or"],
                "p_value": r["p_value"],
                "q_value": r["q_value"],
                "n_tests": r["n_tests"],
            }
        )
    for _, r in mediation_df.iterrows():
        main_rows.append(
            {
                "analysis": "ii_mediation_export_to_unknown",
                "group": r["model"],
                "metric": "OR_export_to_unknown",
                "n_genomes": r["n_genomes"],
                "n_genes": r["n_genes"],
                "estimate": r["or_export"],
                "ci95_low": r["ci95_low_or"],
                "ci95_high": r["ci95_high_or"],
                "p_value": r["p_value_export"],
                "q_value": r["q_value_export"],
                "n_tests": r["n_tests"],
            }
        )
    for _, r in spearman_df.iterrows():
        main_rows.append(
            {
                "analysis": "iii_distance_from_known_vs_pNpS",
                "group": r["phylum"],
                "metric": "Spearman_distance_vs_pNpS",
                "n_genomes": r["n_genomes"],
                "n_genes": r["n_matched_genes"],
                "estimate": r["spearman_distance_vs_pNpS"],
                "ci95_low": r["ci95_low_distance"],
                "ci95_high": r["ci95_high_distance"],
                "p_value": r["p_value"],
                "q_value": r["q_value"],
                "n_tests": r["n_tests"],
            }
        )
    for _, r in weisman_df.iterrows():
        main_rows.append(
            {
                "analysis": "iv_weisman_detection_failure_share",
                "group": f"{r['stratification']}:{r['stratum']}",
                "metric": "expected_share_explained",
                "n_genomes": r["n_genomes"],
                "n_genes": r["n_unknown_genes"],
                "estimate": r["expected_share_explained"],
                "ci95_low": r["ci95_low_share"],
                "ci95_high": r["ci95_high_share"],
                "p_value": math.nan,
                "q_value": math.nan,
                "n_tests": 0,
            }
        )
    pd.DataFrame(main_rows).to_csv(tsv_out, sep="\t", index=False)

    # Build comprehensive human-readable summary text
    lines = [
        "=== Package 3: Hypothesis C — Unknown Genes & Evolutionary Rate Summary (c_unknown_fast.py) ===",
        f"Input gene_counts: {args.gene_counts}",
        f"Input uniref_best: {args.uniref}",
        f"Input taxonomy:    {args.taxonomy if args.taxonomy else 'None (inferred from set)'}",
        f"Genome bootstrap draws: {n_boot} (seed={args.seed})",
        f"Genes analyzed: {len(df)} (known={int(np.sum(~df['dark_bool']))}, unknown={int(np.sum(df['dark_bool']))}) across {df['genome'].nunique()} genome(s)",
        "",
        "--------------------------------------------------------------------------------",
        "(i) Empirical-Bayes Gene-Level pN/pS Shrinkage, Decile Dose-Response & Conditional Logistic Slope",
        "--------------------------------------------------------------------------------",
        "Empirical-Bayes Shrinkage Explanation:",
        "  Raw single-gene pN/pS = (n_N / N_sites) / (n_S / S_sites) is noisy or undefined when n_S = 0.",
        "  Conditioning on total variable sites m_i = n_{N,i} + n_{S,i} in gene i of genome g,",
        "  n_{N,i} | m_i, omega_i ~ Binomial(m_i, theta_i) with theta_i = (omega_i * r_i) / (omega_i * r_i + 1),",
        "  where r_i = N_sites,i / S_sites,i. Placing a conjugate Beta(M_g * theta_{0,i}, M_g * (1 - theta_{0,i}))",
        "  prior centered at the genome mean omega_g (equivalently independent Gamma-Poisson priors on p_N and p_S),",
        "  with concentration M_g estimated by empirical-Bayes method of moments from between-gene overdispersion,",
        "  yields the posterior shrunk estimator:",
        "      eb_pNpS_i = (S_sites,i / N_sites,i) * (n_{N,i} + M_g * theta_{0,i}) / (n_{S,i} + M_g * (1 - theta_{0,i})).",
        "  Genes with zero variants shrink smoothly to omega_g; genes with high variant counts approach raw pN/pS.",
        "",
        "Dose-Response across Deciles of Shrunk pN/pS (within genome x length_class, ALL phyla):",
    ]
    dec_all = decile_df[decile_df["phylum"] == "ALL"]
    for _, r in dec_all.iterrows():
        lines.append(
            f"  - Decile D{int(r['decile']):02d} (mean eb_pNpS={r['mean_eb_pNpS']:.4f}): "
            f"P(unknown) = {r['prob_unknown']:.4f} (95% CI [{r['ci95_low']:.4f}, {r['ci95_high']:.4f}]), "
            f"OR vs D01 = {r['or_vs_decile1']:.3f} (n_unknown={r['n_unknown']}/{r['n_genes']})"
        )

    lines.append("")
    lines.append("Conditional Logistic Slope of P(unknown) ~ log(eb_pNpS) [stratified by genome x length_class x cov_class]:")
    for _, r in clogit_df.iterrows():
        lines.append(
            f"  - Phylum {r['phylum']:20s}: slope={r['slope_log_pNpS']:.4f} "
            f"(OR={r['or_per_log_pNpS']:.4f}, 95% CI [{r['ci95_low_or']:.4f}, {r['ci95_high_or']:.4f}]), "
            f"p={r['p_value']:.3e}, q={r['q_value']:.3e} (n_genomes={r['n_genomes']}, n_genes={r['n_genes']})"
        )

    lines.extend(
        [
            "",
            "--------------------------------------------------------------------------------",
            "(ii) Mediation Analysis: Odds Ratio export -> unknown Before and After Adjustment",
            "--------------------------------------------------------------------------------",
        ]
    )
    for _, r in mediation_df.iterrows():
        lines.append(
            f"  - {r['model']:28s}: OR_export={r['or_export']:.4f} "
            f"(95% CI [{r['ci95_low_or']:.4f}, {r['ci95_high_or']:.4f}]), p={r['p_value_export']:.3e}, q={r['q_value_export']:.3e}"
            + (
                f" | Delta_logOR={r['delta_log_or_vs_unadj']:.4f}, Prop_mediated={100.0 * r['prop_mediated']:.1f}% "
                f"(95% CI [{100.0 * r['ci95_low_prop_mediated']:.1f}%, {100.0 * r['ci95_high_prop_mediated']:.1f}%], p_med={r['p_mediation_attenuation']:.3e})"
                if r["model"] != "1_unadjusted"
                else ""
            )
        )

    lines.extend(
        [
            "",
            "--------------------------------------------------------------------------------",
            "(iii) Continuous Distance from Known Space (-bit_score / L_aa) vs Shrunk pN/pS",
            "--------------------------------------------------------------------------------",
        ]
    )
    for _, r in spearman_df.iterrows():
        lines.append(
            f"  - Phylum {r['phylum']:20s}: Spearman(distance, eb_pNpS) = {r['spearman_distance_vs_pNpS']:+.4f} "
            f"[cov-stratified: {r['spearman_cov_stratified']:+.4f}, Spearman(bit_score/aa, eb_pNpS) = {r['spearman_bitscore_per_aa_vs_pNpS']:+.4f}], "
            f"95% CI [{r['ci95_low_distance']:+.4f}, {r['ci95_high_distance']:+.4f}], "
            f"p={r['p_value']:.3e}, q={r['q_value']:.3e} (n_genomes={r['n_genomes']}, n_matched={r['n_matched_genes']})"
        )

    lines.extend(
        [
            "",
            "--------------------------------------------------------------------------------",
            "(iv) Weisman et al. (2020) Homology Detection-Failure Calculation",
            "--------------------------------------------------------------------------------",
            f"  Search threshold mode: {weisman_meta.get('thresh_mode', 'NA')}",
            f"  Fitted bit-score model on matched genes (n={weisman_meta.get('n_matched_train', 0)}):",
            f"    beta_log_L_aa = {weisman_meta.get('beta_log_L_aa', math.nan):+.4f}, "
            f"beta_log_pNpS = {weisman_meta.get('beta_log_pNpS', math.nan):+.4f}, "
            f"beta_pNpS = {weisman_meta.get('beta_pNpS', math.nan):+.4f}, "
            f"residual sigma_log_bit = {weisman_meta.get('sigma_log_bit', math.nan):.4f}",
            "",
            "  Predicted Detection-Failure Share Among Unknown Genes:",
        ]
    )
    for _, r in weisman_df.iterrows():
        lines.append(
            f"  - {r['stratification']:13s} | {r['stratum']:18s}: n_unknown={r['n_unknown_genes']}, "
            f"expected_share_explained={100.0 * r['expected_share_explained']:.1f}% "
            f"(95% CI [{100.0 * r['ci95_low_share']:.1f}%, {100.0 * r['ci95_high_share']:.1f}%]), "
            f"share(P_fail>=0.5)={100.0 * r['share_p_fail_ge_050']:.1f}%, "
            f"unexplained_slow_long={r['n_unexplained_slow_long']}"
        )

    lines.extend(
        [
            "",
            f"  Unexplained Unknown Genes (slow-evolving, long >=600 nt, yet unknown with P_fail < 0.25): {len(unexp_df)} genes",
            f"  (Full list written to {unexp_path}; top 10 shown below):",
        ]
    )
    for _, r in unexp_df.head(10).iterrows():
        lines.append(
            f"    * {r['gene']} ({r['genome']}, {r['phylum']}): length={r['length']} nt, "
            f"exported={r['exported']}, eb_pNpS={r['eb_pNpS']:.4f} (genome_mean={r['genome_mean_pNpS']:.4f}), "
            f"pred_bit_score={r['pred_bit_score']:.1f} vs thresh={r['bit_threshold']:.1f}, "
            f"P_fail={r['prob_detection_failure']:.4f}"
        )

    lines.extend(
        [
            "",
            "  Assumptions and Why This Is an Approximation of Weisman et al. (2020):",
            "  1. Within-species constraint (pN/pS) as proxy for macroevolutionary divergence rate (dN):",
            "     Weisman et al. (2020) estimate protein divergence rates from syntenic orthologs across focal",
            "     outgroup species at known divergence times t. Here, unknown genes lack database homologs and",
            "     syntenic outgroup alignments, so we use intraspecific selective constraint (shrunk pN/pS) as a",
            "     proxy for relative long-term amino-acid substitution rate, assuming rank-order constraint is",
            "     conserved between polymorphism and macroevolutionary divergence.",
            "  2. Unknown and variable phylogenetic distance t to the nearest UniRef50 relative:",
            "     Against UniRef50, the divergence time t to the closest database relative depends on clade",
            "     sampling density and horizontal gene transfer. Genome fixed effects alpha_g absorb the mean",
            "     phylogenetic distance of each MAG to UniRef50, while gene-to-gene variation in t enters the",
            "     residual variance sigma^2.",
            "  3. Left-truncation of the training set (matched genes have bit_score >= T_bit):",
            "     Genes with a match are observed conditional on exceeding the search threshold T_bit. Without",
            "     truncation adjustment, fast-evolving or short genes that happen to pass T_bit attenuate the",
            "     fitted rate slope toward zero (a conservative bias that underestimates detection failure).",
            "     We mitigate this via truncated-normal inverse-Mills-ratio refinement.",
            "  4. Uniform evolutionary rate along the protein (no localized conserved motifs):",
            "     Like Weisman et al.'s homogeneous scaling model, predicting total bit score from whole-gene",
            "     length and pN/pS assumes divergence is distributed across the gene rather than sparing a short,",
            "     high-scoring conserved domain.",
            "",
            f"Consolidated TSV written to: {tsv_out}",
        ]
    )
    summary_out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
