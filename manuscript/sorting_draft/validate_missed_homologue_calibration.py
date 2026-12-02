#!/usr/bin/env python3
"""Validation of the model that predicts whether a homologue would be missed by the database search
(run_weisman_detection_failure in c_unknown_fast.py). Genes with a database match are known to have a homologue.
The search threshold is raised to T2 bits: genes scoring below T2 are hidden (treated as without a match), the model
is fitted on the genes scoring at least T2, and its predicted probability of a score below T2 is compared with which
genes were in fact hidden. Reported: predicted against observed share hidden, overall, by fifth of predicted
probability and for Thermoplasmatota; and the area under the ROC curve.
Calibration: genes are grouped into ten bins of predicted probability (deciles of the matched genes; the many genes
with a predicted probability near zero share the lower bins), and the mean predicted and observed shares are written
per bin (OUT/missed_homologue_calibration.tsv), with the expected calibration error (bin-size-weighted mean absolute
difference) and the ratio of observed to predicted hidden genes. Run on bacterial genes (as in the manuscript) and on
Thermoplasmatota genes alone (gene_counts restricted to set == thermoplasmatota and their own UniRef50 search).
Usage: validate_missed_homologue_calibration.py <dir with c_unknown_fast.py> gene_counts.tsv.gz uniref_best.tsv.gz taxonomy.tsv OUT LABEL"""
import sys, numpy as np, pandas as pd
from scipy.stats import norm, rankdata
CODE, GC, UB, TAX, OUT, LAB = sys.argv[1:7]; sys.path.insert(0, CODE); cal = []
import c_unknown_fast as C
orig = C.run_weisman_detection_failure; rows = []
def auc(score, y):
    r = rankdata(score); n1 = y.sum(); n0 = len(y) - n1; return (r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
def wrapped(df, bit_threshold_arg, evalue_threshold, n_boot, rng):
    res = orig(df, bit_threshold_arg, evalue_threshold, n_boot, rng); w0 = res[0]
    matched = w0.bit_score.notna() & (w0.bit_score > 0) & (~w0.dark_bool); t1 = w0.bit_threshold.to_numpy(float)
    print('matched genes', int(matched.sum()), 'median search threshold', float(np.median(t1)), flush=True)
    for T2 in [70, 80, 100, 120, 150]:
        d2 = df.copy(); hide = matched.to_numpy() & (d2.bit_score.to_numpy(float) < T2); d2.loc[hide, 'bit_score'] = np.nan
        w = orig(d2, float(T2), evalue_threshold, 20, np.random.default_rng(1))[0]
        p2 = w.prob_detection_failure.to_numpy(float); mu = w.pred_log_bit_score.to_numpy(float)
        z2 = norm.ppf(np.clip(p2, 1e-9, 1 - 1e-9)); sig = np.nanmedian((np.log(T2) - mu) / np.where(np.abs(z2) > 1e-3, z2, np.nan))
        p1 = norm.cdf((np.log(t1) - mu) / sig); cond = np.clip((p2 - p1) / np.maximum(1 - p1, 1e-9), 0, 1)     # P(score < T2 | score >= actual threshold)
        m = matched.to_numpy(); y = hide[m]; pc = cond[m]; ph = w.phylum.to_numpy()[m]
        row = dict(T2=T2, genes=int(m.sum()), hidden=int(y.sum()), observed_share=float(y.mean()), predicted_share=float(pc.mean()), auc=float(auc(pc, y)), sigma=float(sig))
        r10 = pd.Series(pc).rank(method='first'); b10 = pd.qcut(r10, 10, labels=False)
        for k in range(10):
            s_ = b10.to_numpy() == k; cal.append(dict(set=LAB, T2=T2, bin=k + 1, genes=int(s_.sum()), predicted=float(pc[s_].mean()), observed=float(y[s_].mean())))
        cb = pd.DataFrame([c for c in cal if c['T2'] == T2]); row['ece'] = float((cb.genes * (cb.predicted - cb.observed).abs()).sum() / cb.genes.sum()); row['obs_over_pred'] = float(y.mean() / max(pc.mean(), 1e-12))
        q = pd.qcut(pc, 5, labels=False, duplicates='drop')
        for k in sorted(set(q)): row[f'fifth{k + 1}_pred'] = float(pc[q == k].mean()); row[f'fifth{k + 1}_obs'] = float(y[q == k].mean())
        th = (w['set'].astype(str).str.lower().to_numpy()[m] == 'thermoplasmatota') if 'set' in w.columns else np.char.find(ph.astype(str), 'Thermoplasmatota') >= 0
        if th.any(): row.update(thermo_genes=int(th.sum()), thermo_observed=float(y[th].mean()), thermo_predicted=float(pc[th].mean()))
        # the criteria of the 2,135 genes applied to hidden genes: long, constrained, predicted probability < 0.2
        sl = (w.length.to_numpy()[m] >= 600) & (w.eb_pNpS.to_numpy()[m] <= w.genome_mean_pNpS.to_numpy()[m])
        row.update(long_constrained_genes=int(sl.sum()), long_constrained_hidden=int((sl & y).sum()), long_constrained_hidden_called_unexplained=int((sl & y & (p2[m] < .2)).sum()), long_constrained_pred_share=float(pc[sl].mean()), long_constrained_obs_share=float(y[sl].mean()))
        row.update(thermo_long_constrained=int((sl & th).sum()), thermo_long_constrained_hidden=int((sl & th & y).sum()), thermo_long_constrained_obs_share=float(y[sl & th].mean()) if (sl & th).any() else float('nan'))
        dk = w.dark_bool.to_numpy() & (w['set'].astype(str).str.lower().to_numpy() == 'thermoplasmatota'); sld = dk & (w.length.to_numpy() >= 600) & (w.eb_pNpS.to_numpy() <= w.genome_mean_pNpS.to_numpy()); row.update(thermo_dark=int(dk.sum()), thermo_dark_long_constrained=int(sld.sum()))
        rows.append(row); print(row, flush=True)
    pd.DataFrame(rows).assign(set=LAB).to_csv(OUT + '/missed_homologue_validation.tsv', sep='\t', index=False, float_format='%.4g')
    pd.DataFrame(cal).to_csv(OUT + '/missed_homologue_calibration.tsv', sep='\t', index=False, float_format='%.4g')
    return res
C.run_weisman_detection_failure = wrapped
C.main(['--gene-counts', GC, '--uniref', UB, '--taxonomy', TAX, '--out', OUT + '/c_unknown_fast.tsv', '--n-boot', '50', '--seed', '42'])
