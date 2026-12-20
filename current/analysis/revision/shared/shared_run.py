#!/usr/bin/env python3
"""Evaluate screen, tree, robust permutation, matched pairs and grouping on identical draws."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd

from analysis import ROOT, rpm, fit_sparse, prepare_phenotype, gene_contrasts
from conditional import filter_calls
from pair_baseline import PairModel, simulate
from prepare import initialise


def rule_stats(key, name, idx, sign, truth, true_sign, screen_tested, X, ok):
    hit = np.isin(idx, truth)
    true = idx[hit]
    false = idx[~hit]
    if len(false) and len(truth):
        xs = X[np.asarray(ok)]
        x = xs[:, false]
        planted = xs[:, truth]
        overlap = (x.T @ planted).toarray()
        union = np.asarray(x.sum(0)).ravel()[:, None] + np.asarray(planted.sum(0)).ravel()[None, :] - overlap
        related = int((np.max(overlap / np.maximum(union, 1), axis=1) >= .3).sum())
    else:
        related = 0
    wrong = int(sum(int(s != true_sign[i]) for i, s in zip(true, sign[hit]))) if sign is not None else 0
    tested_count = int(np.isin(truth, screen_tested).sum())
    return dict(contrast=key, rule=name, calls=len(idx), true=len(true), wrong_sign=wrong,
                false=len(false), false_carrier_overlap=related, planted_screen_testable=tested_count)


def run(args):
    case = ROOT / 'results' / f'n{args.nplant:03d}_h{args.h2:.2f}_s{args.replicate:02d}'
    if (case / 'calls.tsv').is_file():
        print(f'{case} already complete')
        return
    case.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='shared-proteome-', dir=os.environ['TMPDIR']) as d:
        work = Path(d)
        cohort, code = initialise(work)
        T, P, X, names, mi, trees = rpm.load_inputs(cohort)
        assert len(T) == len(P) == 5437 and len(names) == 125787
        sim_x = X[[mi[m] for m in P.index]]
        Psim, truth = simulate(P, sim_x, trees, args.nplant, args.h2, args.replicate)
        infile = cohort / 'q4_species_pref.tsv'
        Psim.to_csv(infile, sep='\t', float_format='%.17g')
        Psim = pd.read_csv(infile, sep='\t', index_col=0)
        truth_records = [(k, names[i], value) for k, (ii, e) in truth.items() for i, value in zip(ii, e)]
        pd.DataFrame(truth_records, columns=['contrast', 'family', 'effect']).to_csv(case / 'truth.tsv', sep='\t', index=False)
        (case / 'simulated_preference.sha256').write_text(hashlib.sha256(infile.read_bytes()).hexdigest() + '\n')
        pd.DataFrame(Psim[[rpm.VARS[k][0] for k in rpm.VARS]]).to_csv(case / 'simulated_preferences.tsv.gz', sep='\t', float_format='%.17g')
        T['size'] = np.log10(T.size_bp / (T.completeness / 100))
        with (case / 'screen.log').open('w') as stream:
            subprocess.run([sys.executable, code / 'habitat_markers.py', cohort, work / 'screen', '--cov',
                            'completeness,contamination,size', '--cov-both', '--perm', '0', '--splits', '0'],
                           stdout=stream, stderr=subprocess.STDOUT, check=True)
        with (case / 'tree.log').open('w') as stream:
            subprocess.run([sys.executable, code / 'tree_markers.py', cohort, cohort / 'bac120.tree', cohort / 'ar53.tree',
                            work / 'screen.tsv.gz', work / 'tree'],
                           stdout=stream, stderr=subprocess.STDOUT, check=True)
        screen = pd.read_csv(work / 'screen.tsv.gz', sep='\t', index_col=0, float_precision='round_trip')
        tree = pd.read_csv(work / 'tree.tsv.gz', sep='\t', index_col=0, float_precision='round_trip')
        assert list(screen.index) == list(tree.index) == names
        S = pd.read_csv(ROOT.parents[1] / 'sorting_draft/results/rp_validation/species_pref_se.tsv.gz', sep='\t').set_index('mag')
        seeds = np.random.default_rng(31 + args.replicate)
        prepared = {k: prepare_phenotype(T, Psim, mi, trees, S, args.permutations, seeds, k) for k in rpm.VARS}
        edges = np.load(ROOT / 'adjacency.npy', mmap_mode='r')
        positions = dict(zip(names, range(len(names))))

        def solve(k):
            before = time.monotonic()
            col = rpm.VARS[k][0]
            Y, mats, indices, scale, mix = prepared[k]
            ids, G = gene_contrasts(X, names, mats, indices, dense=False)
            ix = np.array([positions[i] for i in ids])
            tp, p, draws = fit_sparse(Y, G)
            q = np.full(len(p), np.nan)
            use = np.isfinite(p)
            q[use] = rpm.bh(p[use])
            tr = tree[f't_{k}'].to_numpy()
            ts = screen[f't_{k}'].to_numpy()
            cs = screen[f'q_{k}'].lt(.05).to_numpy()
            ct = tree[f'q_{k}'].lt(.05).to_numpy()
            cr = np.zeros(len(names), dtype=bool)
            cr[ix] = q < .05
            sr = np.full(len(names), np.nan)
            sr[ix] = np.sign(tp)
            sgn = np.sign(ts)
            st = np.sign(tr)
            screen_testable = np.flatnonzero(np.isfinite(ts))
            crs = cr & cs & (sr == sgn)
            all_three = crs & ct & (st == sgn)
            paired = PairModel(T, Psim, X, mi, trees, k)
            ci, si = paired.fit(Psim)
            signed = (('screen', cs, sgn), ('tree', ct, st), ('permutation', cr & np.isfinite(ts), sr),
                      ('screen_tree', cs & ct & (sgn == st), sgn), ('screen_permutation', crs, sgn),
                      ('three', all_three, sgn))
            chosen, effects = truth[k]
            true_sign = dict(zip(chosen, np.sign(effects)))
            ok = np.isfinite(Psim[col].reindex(T.index))
            counts = []
            for label, call, sign in signed:
                selected = np.flatnonzero(call)
                counts.append(rule_stats(k, label, selected, sign[selected], chosen, true_sign, screen_testable, X, ok))
            counts.append(rule_stats(k, 'matched_pairs', ci, si, chosen, true_sign, screen_testable, X, ok))
            called = np.flatnonzero(all_three)
            retained, n_edges, inseparable = filter_calls(called, X, T, Psim, trees, mi, col, edges)
            counts.append(rule_stats(k, 'conditional', retained, sgn[retained], chosen, true_sign, screen_testable, X, ok))
            f = pd.DataFrame(dict(og=ids, p=p, q=q, t=tp, draws=draws))
            assert f.og.is_unique and f.q.notna().sum() == int(use.sum())
            # Retain exact family calls, and the complete distribution needed to independently verify BH.
            f.to_csv(case / f'permutation_{k}.tsv.gz', sep='\t', index=False, float_format='%.17g')
            family_names = np.asarray(names)
            pd.DataFrame(dict(og=family_names[called], sign=sgn[called].astype(int),
                              retained=np.isin(called, retained))).to_csv(
                case / f'intersection_{k}.tsv', sep='\t', index=False)
            selected = np.flatnonzero(cs | ct)
            pd.DataFrame(dict(og=family_names[selected], screen=cs[selected], tree=ct[selected],
                              t_screen=ts[selected], t_tree=tr[selected])).to_csv(
                case / f'first_test_calls_{k}.tsv.gz', sep='\t', index=False, float_format='%.17g')
            pd.DataFrame(dict(og=family_names[ci], sign=np.asarray(si, dtype=int))).to_csv(
                case / f'matched_pairs_{k}.tsv', sep='\t', index=False)
            details = dict(contrast=k, permutation_tested=int(use.sum()), permutation_sig=int((q < .05).sum()),
                           total_draws=int(draws.sum()), at_max=int((draws == args.permutations).sum()),
                           pair_tested=len(paired.valid), pair_planted_tested=int(np.isin(chosen, paired.valid).sum()),
                           physical_edges=n_edges, inseparable_blocks=inseparable,
                           scale=scale, mix=mix, seconds=time.monotonic() - before)
            print(k, len(ids), len(called), len(retained), details['seconds'], flush=True)
            return counts, details

        with ThreadPoolExecutor(max_workers=args.contrast_workers) as pool:
            result = list(pool.map(solve, rpm.VARS))
        identifier = dict(nplant=args.nplant, share=args.h2, replicate=args.replicate, genomes=len(T),
                          nperm=args.permutations)
        details = pd.DataFrame([i for _, i in result]).assign(**identifier)
        details.to_csv(case / 'diagnostics.tsv', sep='\t', index=False)
        counts = pd.DataFrame([row for rows, _ in result for row in rows]).assign(**identifier)
        counts.to_csv(case / 'calls.partial.tsv', sep='\t', index=False)
        (case / 'calls.partial.tsv').rename(case / 'calls.tsv')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('nplant', type=int)
    parser.add_argument('h2', type=float)
    parser.add_argument('replicate', type=int)
    parser.add_argument('--permutations', type=int, default=1000)
    parser.add_argument('--contrast-workers', type=int, default=2)
    run(parser.parse_args())


if __name__ == '__main__':
    main()
