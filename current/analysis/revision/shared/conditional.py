"""Frozen conditional grouping filter on the shared simulated discoveries."""
import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from analysis import rpm


def fitch_changes(tree, x, mi):
    n = x.shape[1]

    def visit(clade):
        if clade.is_terminal():
            if clade.name not in mi:
                return None
            return np.where(x[mi[clade.name]] > 0, 2, 1).astype(np.uint8), np.zeros(n, dtype=int)
        children = [state for child in clade.clades if (state := visit(child)) is not None]
        if not children:
            return None
        states, counts = children[0]
        for s, v in children[1:]:
            overlap = states & s
            changes = overlap == 0
            counts = counts + v + changes
            states = np.where(changes, states | s, overlap)
        return states, counts

    return visit(tree.root)[1]


def filter_calls(called, X, T, P, trees, mi, col, edges):
    n = len(called)
    if n < 2:
        return np.array([], dtype=int), 0, 0
    x = X[:, called].toarray()
    overlap = x.T @ x
    prevalence = x.sum(0)
    jac = overlap / np.maximum(prevalence[:, None] + prevalence[None, :] - overlap, 1)
    groups = fcluster(linkage(squareform(np.clip(1 - jac, 0, 1), checks=False), method='complete'),
                      t=.2, criterion='distance')
    parent = {int(g): int(g) for g in np.unique(groups)}

    def find(group):
        while parent[group] != group:
            parent[group] = parent[parent[group]]
            group = parent[group]
        return group

    idx = np.full(X.shape[1], -1, dtype=int)
    idx[called] = np.arange(n)
    a, b = idx[edges]
    relevant = (a >= 0) & (b >= 0)
    for i, j in zip(a[relevant], b[relevant]):
        parent[find(groups[i])] = find(groups[j])
    groups = np.array([find(g) for g in groups])
    unique, n_members = np.unique(groups, return_counts=True)
    cov = T[['completeness', 'contamination', 'size']].to_numpy(float)
    p = P[col].reindex(T.index).to_numpy(float)
    eligible = set(T.index[np.isfinite(p) & np.isfinite(cov).all(1)])
    xc, yc, zc = [], [], []
    changes = np.zeros(n, dtype=int)
    for tree in trees:
        changes += fitch_changes(tree, x, mi)
        tr = rpm.Tree(tree, eligible)
        rows = [mi[m] for m in tr.tipnames]
        xc.append(tr.pic(x[rows])[0])
        yc.append(tr.pic(p[rows, None])[0][:, 0])
        zc.append(tr.pic(cov[rows])[0])
    x_fit = np.vstack(xc)
    y_fit = np.concatenate(yc)
    q = np.linalg.qr(np.vstack(zc))[0]
    x_fit -= q @ (q.T @ x_fit)
    y_fit -= q @ (q.T @ y_fit)
    pooled = np.column_stack([x_fit[:, groups == group].mean(1) for group in unique])
    sd = pooled.std(0)
    testable = sd > 1e-8
    if not testable.any():
        return np.array([], dtype=int), int(relevant.sum()), int((n_members > 1).sum())
    pooled = pooled[:, testable] / sd[testable]
    gram = pooled.T @ pooled
    inverse = np.linalg.inv(gram + .1 * len(y_fit) * np.eye(pooled.shape[1]))
    fit = inverse @ (pooled.T @ y_fit)
    error = y_fit - pooled @ fit
    se = np.sqrt(np.maximum(np.mean(error**2) * np.diag(inverse @ gram @ inverse), 1e-15))
    retained = []
    for group, z in zip(unique[testable], fit / se):
        j = np.flatnonzero(groups == group)
        if abs(z) >= 1.96 and changes[j].min() >= 2:
            retained.extend(called[j])
    return np.asarray(retained, dtype=int), int(relevant.sum()), int((n_members > 1).sum())
