"""Geographical preferences with explicit library, visit and detection weights."""
import numpy as np


def transect_preference(weights, detected, design, draw, balance_visits=False):
    """Return abundance-weighted position and detected-site count per species.

    design retains indices into weights. draw can repeat sites for a bootstrap.
    Each site is one geographic unit; visits can optionally receive equal weight.
    """
    means, occurrences, positions = [], [], []
    for site in draw:
        d = design[design.site == site]
        if d.empty:
            continue
        idx = d.index.to_numpy()
        if balance_visits:
            mean = np.mean([weights[g.index.to_numpy()].mean(0) for _, g in d.groupby('trip')], axis=0)
        else:
            mean = weights[idx].mean(0)
        means.append(mean)
        occurrences.append(detected[idx].any(0))
        positions.append(d.transect_km.mean())
    if not means:
        raise ValueError('No libraries remain for the transect estimate')
    M = np.asarray(means)
    if not np.all(np.isfinite(M)) or np.any(M < 0):
        raise ValueError('Geographic weights must be finite and nonnegative')
    denominator = M.sum(0)
    out = np.full(M.shape[1], np.nan)
    np.divide((M * np.asarray(positions)[:, None]).sum(0), denominator, out=out, where=denominator > 0)
    return out, np.asarray(occurrences).sum(0)
