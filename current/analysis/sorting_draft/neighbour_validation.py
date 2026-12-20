#!/usr/bin/env python3
"""Accuracy of the neighbour-based functional category against simple baselines, and its confusion table.
Test set: families with an assigned category, treated as unassigned (q2_neighbour_calls.tsv.gz)."""
import pandas as pd, numpy as np
B = pd.read_csv('../fable-pilots/explore6/q2_neighbour_calls.tsv.gz', sep='\t').set_index('og')
kn = B[B.cls == 'known function'].copy(); kn['ok'] = kn.pcat == kn.true
print('test families', len(kn), 'categories', kn.true.nunique())
rng = np.random.default_rng(3)
for lab, sel in [('all with neighbours', kn.f > 0), ('permissive (weight >= 1, agreement >= 0.7)', (kn.f >= 1) & (kn.share >= .7)), ('strict (weight >= 2, agreement >= 0.9)', (kn.f >= 2) & (kn.share >= .9))]:
    X = kn[sel]; p = X.true.value_counts(normalize=True)
    maj = p.iloc[0]; rand = (p ** 2).sum()
    # accuracy per true category (recall) and per predicted category (precision), macro averages
    rec = X.groupby('true').ok.mean(); prec = X.groupby('pcat').ok.mean()
    bs = [X.ok.values[rng.integers(0, len(X), len(X))].mean() for _ in range(1000)]
    print(f'\n{lab}: n {len(X)}; accuracy {X.ok.mean():.3f} (95% {np.percentile(bs, 2.5):.3f} to {np.percentile(bs, 97.5):.3f}); always-most-frequent category ({p.index[0]}) {maj:.3f}; random by frequency {rand:.3f}; macro recall {rec.mean():.3f}; macro precision {prec.mean():.3f}')
    print('  per true category (n, recall):', '; '.join(f'{k} {int((X.true == k).sum())} {v:.2f}' for k, v in rec.sort_values(ascending=False).items()))
    if lab.startswith('permissive'):
        top = p.index[:10]; C = pd.crosstab(X.true.where(X.true.isin(top), 'other'), X.pcat.where(X.pcat.isin(top), 'other')); print(C.to_string()); C.to_csv('e_confusion_permissive.tsv', sep='\t')
