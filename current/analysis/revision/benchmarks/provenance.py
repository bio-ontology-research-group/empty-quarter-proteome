#!/usr/bin/env python3
"""Compare input snapshots and the archived Table S10 pilot's planted-family list."""
import os
from pathlib import Path
import tarfile
import tempfile

from Bio import Phylo
import pandas as pd

from calibration import stage_inputs
from pair_baseline import simulate
from precision import HERE, INPUT, SOURCE, VARS
import robust_permutration as rpm


ARCHIVE = HERE.parent / 'inputs/local_pilot_evidence.tar'


def main():
    with tarfile.open(ARCHIVE) as archive:
        with archive.extractfile('n30_l1.00_s001/truth.tsv') as handle:
            truth = pd.read_csv(handle, sep='\t')
    truth = truth.set_index(['variable', 'family']).effect
    with tempfile.TemporaryDirectory(prefix='proteome-provenance-', dir=os.environ['TMPDIR']) as d:
        work = Path(d)
        legacy, final = work / 'legacy', work / 'final'
        stage_inputs(legacy, legacy=True); stage_inputs(final)
        rows = []
        for label, inputs in (('earlier catalogue', legacy), ('final preference mask', INPUT), ('final cohort', final)):
            T, P, X, names, mi, _ = rpm.load_inputs(inputs)
            raw = [Phylo.read(inputs / f, 'newick') for f in ('bac120.tree', 'ar53.tree')]
            x_sim = X[[mi[m] for m in P.index]]
            _, chosen = simulate(P, x_sim, raw, 30, 1, 1)
            for k in VARS:
                ii, e = chosen[k]
                generated = pd.Series(e, index=[names[i] for i in ii])
                expected = truth.loc[k]
                overlap = generated.index.intersection(expected.index)
                n = len(raw[0].get_terminals()) + len(raw[1].get_terminals())
                rows.append(dict(input=label, contrast=k, genomes=len(T), tree_tips=n,
                                 phenotypes=P[rpm.VARS[k][0]].count(), planted=len(ii),
                                 same_archived=len(overlap),
                                 same_archived_with_sign=int((generated.loc[overlap] == expected.loc[overlap]).sum())))
        pd.DataFrame(rows).to_csv(HERE / 'pilot_provenance.tsv', sep='\t', index=False)


if __name__ == '__main__':
    main()
