#!/usr/bin/env python3
"""Index the retained catalogue adjacency graph by final-cohort family position."""
import gzip
import os
from pathlib import Path
import tempfile

import numpy as np

from analysis import ROOT, rpm
from prepare import initialise


def main():
    with tempfile.TemporaryDirectory(prefix='proteome-shared-edges-', dir=os.environ['TMPDIR']) as d:
        cohort, _ = initialise(Path(d))
        _, _, _, names, _, _ = rpm.load_inputs(cohort)
    positions = dict(zip(names, range(len(names))))
    sources, targets = [], []
    with gzip.open(ROOT / 'physical_operon_edges.tsv.gz', 'rt') as f:
        next(f)
        for line in f:
            a, b, _, _, _ = line.split('\t')
            if a in positions and b in positions:
                sources.append(positions[a])
                targets.append(positions[b])
    np.save(ROOT / 'adjacency.npy', np.array([sources, targets], dtype=np.int32))
    print(len(sources), 'retained physical edges with both endpoints in the 5,437-genome family catalogue')


if __name__ == '__main__':
    main()
