#!/usr/bin/env python3
"""Replay screen and tree counts for the archived input snapshots and current cohort."""
import argparse
import os
from pathlib import Path
import tempfile

import pandas as pd

from calibration import planted, stage_inputs, masks
from precision import HERE, INPUT, SOURCE, VARS, copy_precision_scripts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mixed', action='store_true', help='Original phenotype mask on later trees and vice versa.')
    args = parser.parse_args()
    original = pd.read_csv(SOURCE / 'results/rp_benchmark/sim_summary_all.tsv', sep='\t')
    original = original.loc[(original.nplant == 30) & (original.lam == 1) & original.sim.isin([1, 2])]
    rows = []
    with tempfile.TemporaryDirectory(prefix='proteome-replay-', dir=os.environ['TMPDIR']) as d:
        work = Path(d)
        code = work / 'code'; code.mkdir()
        copy_precision_scripts(code, sparse_contrasts=True)
        configurations = ('early phenotypes later trees', 'later phenotypes early trees') if args.mixed else (
            'earlier catalogue', 'final preference mask', 'final cohort')
        for label in configurations:
            case_work = work / label; case_work.mkdir()
            cohort = case_work / 'cohort'
            if label == 'final preference mask':
                cohort = INPUT
            else:
                stage_inputs(cohort, legacy=(label != 'final cohort'))
                files = ()
                if label == 'early phenotypes later trees':
                    files = ('bac120.tree', 'ar53.tree')
                elif label == 'later phenotypes early trees':
                    files = ('q4_species_pref.tsv',)
                for f in files:
                    (cohort / f).unlink()
                    (cohort / f).symlink_to(INPUT / f)
            for seed in (1, 2):
                run = planted(case_work, code, cohort, 1, seed, 30)
                test = pd.read_csv(run / 'main.tsv.gz', sep='\t', index_col=0)
                tree = pd.read_csv(run / 'tree.tsv.gz', sep='\t', index_col=0)
                truth = pd.read_csv(run / 'truth.tsv', sep='\t')
                for k in VARS:
                    chosen = set(truth.loc[truth.contrast.eq(k), 'family'])
                    hits = {
                        'screen': test[f'q_{k}'] < .05,
                        'tree': tree[f'q_{k}'] < .05,
                        'both': masks(test, tree, k),
                    }
                    for rule, selected in hits.items():
                        ref = original.loc[(original.sim == seed) & (original['var'] == k) & (original.rule == rule)].iloc[0]
                        rows.append(dict(input=label, replicate=seed, contrast=k, rule=rule, calls=int(selected.sum()),
                                         s2_calls=int(ref.discoveries), planted=len(chosen & set(selected.index[selected])),
                                         s2_planted=int(ref.true)))
    suffix = '_mixed' if args.mixed else ''
    pd.DataFrame(rows).to_csv(HERE / f'first_two_test_replay{suffix}.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
