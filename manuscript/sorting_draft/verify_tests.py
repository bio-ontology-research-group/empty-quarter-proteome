#!/usr/bin/env python3
"""Fail on missing/duplicate families, missingness changes, changed calls or statistics."""
import sys
import numpy as np
import pandas as pd


def compare(expected, observed, name, rtol=0.002, atol=0.0001):
    if expected.index.has_duplicates or observed.index.has_duplicates:
        raise ValueError(f'{name}: duplicate family identifiers')
    if set(expected.index) != set(observed.index):
        raise ValueError(f'{name}: missing or extra family identifiers')
    observed = observed.reindex(expected.index)
    for col in expected:
        if col not in observed:
            raise ValueError(f'{name}: missing column {col}')
        x, y = expected[col].to_numpy(float), observed[col].to_numpy(float)
        if not np.array_equal(np.isnan(x), np.isnan(y)):
            raise ValueError(f'{name}/{col}: missingness differs')
        if not np.allclose(x, y, rtol=rtol, atol=atol, equal_nan=True):
            raise ValueError(f'{name}/{col}: statistics differ beyond stored precision')
        if col.startswith('q_') and not np.array_equal(x < .05, y < .05):
            raise ValueError(f'{name}/{col}: significant family identities differ')
    print(f'{name}: {len(expected)} families, values and call identities agree')


def verify(base, screen, tree):
    M = pd.read_csv(base, sep='\t', index_col=0, low_memory=False)
    columns = [f'{s}_{k}' for k in ['RS','RD','DS','km'] for s in ['t','q']]
    compare(M[columns], pd.read_csv(screen, sep='\t', index_col=0)[columns], 'screen')
    compare(M[[c+'_tree' for c in columns]].rename(columns={c+'_tree':c for c in columns}),
            pd.read_csv(tree, sep='\t', index_col=0)[columns], 'tree')

if __name__ == '__main__':
    verify(*sys.argv[1:])
