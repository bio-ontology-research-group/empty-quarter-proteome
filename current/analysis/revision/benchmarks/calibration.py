#!/usr/bin/env python3
"""Run calibration cases on the 5,437-genome cohort with full-precision screen/tree.

For the permutation stage, evaluate all possible members of the three-test
intersection. Bound the exact full-catalogue BH calls by assigning uncomputed
p-values 1 (lower call bound) and 0 (upper call bound). When the bounds agree,
the three-test call count is identified without needing all permutation tests.
"""
import argparse
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from Bio import Phylo
import numpy as np
import pandas as pd

from precision import HERE, SOURCE, INPUT, VARS, copy_precision_scripts

sys.path.insert(0, str(SOURCE))
import robust_permutration as rpm

SE = SOURCE / 'results/rp_validation/species_pref_se.tsv.gz'


def stage_inputs(work, legacy=False):
    """Use the final observed preference mask, exclude the contaminant from simulation inputs."""
    work.mkdir()
    excluded = set((INPUT / 'excluded_genomes.txt').read_text().split())
    if legacy:
        legacy_dir = HERE.parent / 'inputs/legacy'
        for path in ('og_by_species.tsv.gz', 'taxonomy_r232.tsv', 'bac120.tree', 'ar53.tree',
                     'q4_species_pref.tsv', 'genome_traits.tsv'):
            (work / path).symlink_to((legacy_dir / path).resolve())
        return
    for f in ('q4_species_pref.tsv', 'genome_traits.tsv'):
        frame = pd.read_csv(INPUT / f, sep='\t')
        assert len(frame) == 5438 and excluded <= set(frame.mag)
        frame.loc[~frame.mag.isin(excluded)].to_csv(work / f, sep='\t', index=False, float_format='%.17g')
    for f in ('og_by_species.tsv.gz', 'taxonomy_r232.tsv'):
        (work / f).symlink_to(INPUT / f)
    for f in ('bac120.tree', 'ar53.tree'):
        tree = Phylo.read(INPUT / f, 'newick')
        for tip in sorted(excluded & {x.name for x in tree.get_terminals()}):
            tree.prune(tip)
        # Preserve small branches with the format they were read at.
        Phylo.write(tree, work / f, 'newick', format_branch_length='%.17g')


def masks(main, tree, k):
    return ((main[f'q_{k}'] < .05) & (tree[f'q_{k}'] < .05)
            & (np.sign(main[f't_{k}']) == np.sign(tree[f't_{k}'])))


def permutation_bounds(key, P, T, X, names, mi, phylos, se, candidate, rng, nperm):
    """Same unshrunk robust test as in the draft, with full-universe BH bounds."""
    col, ncol = rpm.VARS[key]
    ok = np.isfinite(P[col]) & (P[ncol] >= 10)
    sel = {m for m in P.index[ok] if m in mi and np.isfinite(T.completeness[m])
           and np.isfinite(se.get(m, np.nan)) and se[m] > 0}
    trees = [rpm.Tree(ph, sel) for ph in phylos]
    trees = [t for t in trees if len(t.tips) >= 3]
    ys = [P.loc[t.tipnames, col].to_numpy() for t in trees]
    sds = [np.array([se[n] for n in t.tipnames]) for t in trees]
    exts, _, _, _ = rpm.fit_extension(trees, ys, sds)
    matrices = [t.pic(np.eye(len(t.tips)), e)[0] for t, e in zip(trees, exts)]
    yp = np.concatenate([m @ y for m, y in zip(matrices, ys)])
    nulls = [rpm.permutrate(t, y, e, nperm, rng) for t, y, e in zip(trees, ys, exts)]
    yn = np.vstack([m @ n for m, n in zip(matrices, nulls)])
    indices = [[mi[n] for n in t.tipnames] for t in trees]
    subs = [X[i].tocsc() for i in indices]
    total_tips = sum(map(len, indices))
    total_carriers = sum(np.asarray(x.sum(0)).ravel() for x in subs)
    testable = np.flatnonzero((total_carriers >= 5) & (total_tips - total_carriers >= 5))
    # The complete prevalence-eligible universe may contain zero-variance
    # families. Keeping these as 1 in the conservative adjustment and 0 in
    # the optimistic adjustment bounds the effect of excluding them.
    eligible = testable
    candidate_pos = np.flatnonzero(np.asarray(candidate, dtype=bool)[eligible])
    tp, pv = [], []
    for start in range(0, len(candidate_pos), 32):
        j = eligible[candidate_pos[start:start + 32]]
        g = np.vstack([(x_[:, j].T @ m.T).T for x_, m in zip(subs, matrices)])
        t, p, _ = rpm.early_test(yp, yn, g)
        t[(g ** 2).sum(0) == 0] = np.nan
        p[~np.isfinite(t)] = np.nan
        tp.extend(t); pv.extend(p)
    pv = np.asarray(pv)
    good = np.isfinite(pv)
    valid = np.ones(len(eligible), dtype=bool)
    valid[candidate_pos[~good]] = False
    p_low_calls = np.ones(len(eligible)); p_low_calls[candidate_pos] = pv
    q_conservative = np.full(len(eligible), np.nan); q_conservative[valid] = rpm.bh(p_low_calls[valid])
    # Let all uncomputed tests have P=0; counting all of them is most favorable to discoveries.
    p_high_calls = np.zeros(len(eligible)); p_high_calls[candidate_pos] = pv
    q_optimistic = np.full(len(eligible), np.nan); q_optimistic[valid] = rpm.bh(p_high_calls[valid])
    return pd.DataFrame({'family': np.asarray(names)[eligible[candidate_pos]], 't_rp': tp, 'p_rp': pv,
                         'q_rp_upper': q_conservative[candidate_pos], 'q_rp_lower': q_optimistic[candidate_pos]}).set_index('family'), len(eligible)


def gene_null(work, code, cohort, h2, seed):
    src = (SOURCE / 'gene_null_sim.py').read_text()
    src = src.replace("74143, 'RD': 77242, 'DS': 68679, 'km': 86560", "74132, 'RD': 77235, 'DS': 68656, 'km': 86554")
    src = src.replace("269, 'RD': 414, 'DS': 263, 'km': 507", "273, 'RD': 415, 'DS': 263, 'km': 517")
    sim = work / 'gene_null.py'
    sim.write_text(src)
    subprocess.run([sys.executable, sim, cohort, work, str(h2), str(seed), '--code', code, '--keep'], check=True)
    case = work / f'h{h2:.2f}_r{seed:03d}'
    for f in ('bac120.tree', 'ar53.tree'):
        (case / 'in' / f).symlink_to(cohort / f)
    return case


def planted(work, code, cohort, h2, seed, nplant):
    src = (SOURCE / 'rp_plant_sim.py').read_text()
    start = src.index('out.to_csv')
    src = src[:start] + src[start:].replace("float_format='%.6g'", "float_format='%.17g'", 1)
    target = "# ---- tests"
    src = src.replace(target, "pd.DataFrame([(k, ogs[i], e) for k,(pl,eff,ok,sig) in planted.items() for i,e in zip(pl,eff)], columns=['contrast','family','effect']).to_csv(f'{W}/truth.tsv',sep='\\t',index=False)\n" + target)
    src = src.replace("f'{IN}/habitat_markers.py'", f"{str(code / 'habitat_markers.py')!r}")
    src = src.replace("f'{IN}/tree_markers.py'", f"{str(code / 'tree_markers.py')!r}")
    # Independent sensitivity mode writes the truth and phenotype before running association tests.
    src = src.replace('py = sys.executable;', "if os.environ.get('PLANT_INPUTS_ONLY'): sys.exit(0)\npy = sys.executable;")
    sim = work / 'planted.py'
    sim.write_text(src)
    subprocess.run([sys.executable, sim, cohort, SE, work, str(seed), str(h2), str(nplant), '1'], check=True,
                   env=dict(os.environ, PYTHONPATH=str(SOURCE), RP_ONLY_TESTS='1'))
    return work / f'n{nplant}_l{h2:.2f}_s{seed:03d}'


def run_case(args):
    tag = f'{args.mode}_h{args.h2:g}_s{args.seed:02d}' + (f'_n{args.nplant}' if args.mode == 'plant' else '')
    tag += args.suffix
    with tempfile.TemporaryDirectory(prefix=f'proteome-{tag}-', dir=os.environ['TMPDIR']) as d:
        work = Path(d)
        cohort = work / 'cohort'; stage_inputs(cohort)
        code = work / 'code'; code.mkdir(); copy_precision_scripts(code, sparse_contrasts=True)
        if args.mode == 'gene':
            case = gene_null(work, code, cohort, args.h2, args.seed)
        else:
            case = planted(work, code, cohort, args.h2, args.seed, args.nplant)
        main = pd.read_csv(case / 'main.tsv.gz', sep='\t', index_col=0, float_precision='round_trip')
        tree = pd.read_csv(case / 'tree.tsv.gz', sep='\t', index_col=0, float_precision='round_trip')
        T, P, X, names, mi, trees = rpm.load_inputs(case / 'in')
        if args.mode == 'plant':
            (HERE / f'{tag}_truth.tsv').write_bytes((case / 'truth.tsv').read_bytes())
            with (HERE / f'{tag}_phenotype.sha256').open('w') as stream:
                stream.write(hashlib.sha256((case / 'in/q4_species_pref.tsv').read_bytes()).hexdigest() + '\n')
        assert len(T) == len(P) == 5437 and list(main.index) == list(tree.index) == names
        S = pd.read_csv(SE, sep='\t').set_index('mag')
        rng = np.random.default_rng(31 + args.seed if args.mode == 'plant' else 17)
        if args.mode == 'gene':
            retained = pd.read_csv(case / 'markers.tsv', sep='\t')
            matched = {k: set(retained.loc[(retained['var'] == k) & (retained.bh == 'matched'), 'og']) for k in VARS}
            summary_ref = pd.read_csv(case / 'summary.tsv', sep='\t').set_index('var')
            truths = {k: set() for k in VARS}
        else:
            truth = pd.read_csv(case / 'truth.tsv', sep='\t')
            truths = {k: set(truth.loc[truth.contrast == k, 'family']) for k in VARS}
        summaries, all_candidates = [], []
        for k in VARS:
            both = masks(main, tree, k)
            candidates = both if args.mode == 'plant' else both | main.index.isin(matched[k])
            result, eligible = permutation_bounds(k, P, T, X, names, mi, trees, S[f'se_{k}'].to_dict(), candidates, rng, args.permutations)
            result['same_sign'] = np.sign(result.t_rp) == np.sign(main.loc[result.index, f't_{k}'])
            # The margin protects the bounds at the strict threshold from floating-point ties.
            lower = set(result.index[(result.q_rp_upper < .05 - 1e-14) & result.same_sign])
            upper = set(result.index[(result.q_rp_lower < .05 + 1e-14) & result.same_sign])
            pairs = set(main.index[both]); true = truths[k]
            row = dict(contrast=k, screen_tested=int(main[f't_{k}'].notna().sum()),
                       screen=int((main[f'q_{k}'] < .05).sum()), tree=int((tree[f'q_{k}'] < .05).sum()),
                       pairs=len(pairs), pair_true=len(pairs & true), rp_prevalence_eligible=eligible, rp_computed=len(result),
                       three_at_least=len(lower & pairs), three_at_most=len(upper & pairs),
                       three_true_at_least=len(lower & pairs & true), three_true_at_most=len(upper & pairs & true))
            if args.mode == 'gene':
                assert len(matched[k]) == summary_ref.loc[k, 'matched_both']
                row.update(matched_screen_tested=summary_ref.loc[k, 'matched_tested'], matched_pairs=len(matched[k]),
                           matched_three_at_least=len(lower & matched[k]), matched_three_at_most=len(upper & matched[k]))
            summaries.append(row)
            all_candidates.append(result.assign(contrast=k, both=result.index.isin(pairs), planted=result.index.isin(true)))
            print(row, flush=True)
        pd.DataFrame(summaries).to_csv(HERE / f'{tag}.tsv', sep='\t', index=False)
        pd.concat(all_candidates).to_csv(HERE / f'{tag}_candidates.tsv.gz', sep='\t')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode', choices=['plant', 'gene']); p.add_argument('h2', type=float); p.add_argument('seed', type=int)
    p.add_argument('--nplant', type=int, default=30); p.add_argument('--permutations', type=int, default=1000)
    p.add_argument('--suffix', default='', choices=['', '_sparse'], help='Separate repeat-run output names.')
    run_case(p.parse_args())
