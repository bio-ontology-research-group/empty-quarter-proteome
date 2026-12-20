#!/usr/bin/env python3
"""Rerun the observed screen and tree test, preserving float precision in reports."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent.parent / 'sorting_draft'
INPUT = SOURCE / 'inputs'
VARS = ('RS', 'RD', 'DS', 'km')


def copy_precision_scripts(work, sparse_contrasts=False):
    for name in ('habitat_markers.py', 'tree_markers.py'):
        src = (SOURCE / name).read_text()
        assert src.count("float_format='%.17g'") == 1, name
        if sparse_contrasts and name == 'tree_markers.py':
            src = src.replace('Q, _ = np.linalg.qr(Cc)',
                              'Msp = [sp.csr_matrix(M) for M in Ms]\n    Q, _ = np.linalg.qr(Cc)')
            src = src.replace('][:, j].toarray() for tp in tips]', '][:, j] for tp in tips]')
            src = src.replace('ncar = sum(x.sum(0) for x in Xt)', 'ncar = sum(np.asarray(x.sum(0)).ravel() for x in Xt)')
            src = src.replace('[M @ x for M, x in zip(Ms, Xt)]', '[(M @ x).toarray() for M, x in zip(Msp, Xt)]')
            assert 'Msp, Xt' in src
        (work / name).write_text(src)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--sparse', action='store_true')
    args = ap.parse_args()
    suffix = '_sparse' if args.sparse else ''
    with tempfile.TemporaryDirectory(prefix='proteome-precision-', dir=os.environ['TMPDIR']) as d:
        work = Path(d)
        copy_precision_scripts(work, sparse_contrasts=args.sparse)
        for name, args in (
            ('habitat_markers.py', [INPUT, work / 'screen', '--cov', 'completeness,contamination,size',
                                    '--cov-both', '--perm', '0', '--splits', '0']),
            ('tree_markers.py', [INPUT, INPUT / 'bac120.tree', INPUT / 'ar53.tree', work / 'screen.tsv.gz', work / 'tree']),
        ):
            subprocess.run([sys.executable, work / name, *args], check=True)
        reader = lambda p: pd.read_csv(p, sep='\t', index_col=0, float_precision='round_trip')
        s, t = [reader(work / f'{x}.tsv.gz') for x in ('screen', 'tree')]
        ref = reader(SOURCE / 'results/habitat_tests_by_family.tsv.gz')
        rp = reader(SOURCE / 'results/rp_real.tsv.gz').reindex(ref.index)
        nearby = pd.DataFrame([{'contrast': k, 'permutation_q_equal_0.05': int(rp[f'q_{k}'].eq(.05).sum())}
                               for k in VARS])
        nearby.to_csv(HERE / f'permutation_precision{suffix}.tsv', sep='\t', index=False)
        assert s.index.equals(ref.index) and t.index.equals(ref.index)
        active=ref.copy()
        for k in VARS:
            for v in ['t_'+k,'q_'+k]:
                active[v]=s[v];active[v+'_tree']=t[v]
        from flags import flags
        active=flags(active,rp)
        active.to_csv(HERE.parent/'habitat_tests_by_family.tsv.gz',sep='\t',float_format='%.17g',compression={'method':'gzip','mtime':0})
        details = []
        counts = []
        for version in ('published', 'full'):
            screen, tree, pair, triple = [], [], [], []
            for k in VARS:
                qs = ref[f'q_{k}'] if version == 'published' else s[f'q_{k}']
                qt = ref[f'q_{k}_tree'] if version == 'published' else t[f'q_{k}']
                ts = s[f't_{k}']; tt = t[f't_{k}']
                screen.append(qs < .05); tree.append(qt < .05)
                pair.append(screen[-1] & tree[-1] & (np.sign(ts) == np.sign(tt)))
                triple.append(pair[-1] & (rp[f'q_{k}'] < .05) & (np.sign(ts) == np.sign(rp[f't_{k}'])))
                counts.append(dict(version=version, contrast=k, screen=screen[-1].sum(), tree=tree[-1].sum(),
                                   pair=pair[-1].sum(), triple=triple[-1].sum()))
                if version == 'full':
                    for q, r, name in ((qs, ref[f'q_{k}'], 'screen'), (qt, ref[f'q_{k}_tree'], 'tree')):
                        for f in ref.index[(q < .05) != (r < .05)]:
                            details.append(dict(contrast=k, family=f, test=name, q_full=q[f], q_published=r[f],
                                                other_q=qt[f] if name == 'screen' else qs[f], q_permutation=rp[f'q_{k}'][f]))
            counts.append(dict(version=version, contrast='any', **{name: np.any(values, axis=0).sum()
                                for name, values in zip(('screen', 'tree', 'pair', 'triple'), (screen, tree, pair, triple))}))
        pd.DataFrame(counts).to_csv(HERE / f'precision_counts{suffix}.tsv', sep='\t', index=False)
        pd.DataFrame(details).to_csv(HERE / f'precision_changes{suffix}.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
