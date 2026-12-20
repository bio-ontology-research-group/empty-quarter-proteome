"""Spatial sign-flip sensitivity for four residual exposure axes and four traits."""
import argparse
import itertools
from pathlib import Path
import sys

from Bio import Phylo
import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
import environment as env
from conductivity import configure, locate_review
from qaidam import bh

HERE = Path(__file__).resolve().parent
COV = ['completeness', 'contamination', 'size', 'log_dt']
OUTCOMES = ['acidic_excess', 'pi_median', 'frac_pi_lt5', 'predicted_ogt_c']


def run_one_axis(d, traits, trees, a, c, axis, flips, genomes):
    from robust_permutration import Tree

    mask = d[axis].notna().to_numpy()
    obs = d.loc[mask]
    w = env.weights(obs)
    sw = np.sqrt(w)
    local_a = a[mask]
    clean = env.basis(c[mask] * sw[:, None])
    values = obs[axis].to_numpy()
    x = values * sw
    xr = x - clean @ (clean.T @ x)
    residual_fraction = (xr @ xr) / np.dot(w, (values - np.average(values, weights=w))**2)
    y = xr[:, None] * flips[:, obs.block.to_numpy()].T
    y -= clean @ (clean.T @ y)
    pref = (local_a.T @ (sw[:, None] * y)) / np.maximum(local_a.T @ w, 1e-12)[:, None]
    sites = pd.get_dummies(obs.site).to_numpy(float)
    enough = ((sites.T @ local_a) > 0).sum(0) >= 10
    xg = pd.DataFrame(pref, index=genomes)

    for outcome in OUTCOMES:
        eligible = traits.loc[enough, COV + [outcome]].dropna()
        yc = []
        xc = []
        cc = []
        n_tips = 0
        for tree, tips in trees:
            if len(tips & set(eligible.index)) < 10:
                continue
            t = Tree(tree, set(eligible.index))
            cc.append(t.pic(eligible.loc[t.tipnames, COV].to_numpy())[0])
            yc.append(t.pic(eligible.loc[t.tipnames, [outcome]].to_numpy())[0])
            xc.append(t.pic(xg.loc[t.tipnames].to_numpy())[0])
            n_tips += len(t.tipnames)
        z = env.basis(np.vstack(cc))
        xr_pic = np.vstack(xc)
        yr = np.vstack(yc).ravel()
        xr_pic -= z @ (z.T @ xr_pic)
        yr -= z @ (z.T @ yr)
        r = (yr @ xr_pic) / np.sqrt((yr @ yr) * (xr_pic**2).sum(0))
        df = len(yr) - z.shape[1] - 1
        t_value = r * np.sqrt(df / (1 - r**2))
        row = dict(axis=axis, outcome=outcome, observed_t=t_value[0], n_genomes=n_tips,
                   slope=(yr @ xr_pic[:, 0]) / (xr_pic[:, 0] @ xr_pic[:, 0]),
                   residual_variance_fraction=residual_fraction, primary=axis in env.PRIMARY,
                   block_flip_p=(np.abs(t_value) >= abs(t_value[0]) - 1e-10).mean(),
                   spatial_blocks=flips.shape[1], block_sign_patterns=len(flips))
        yield row, np.abs(t_value)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--review', type=Path)
    parser.add_argument('--out', type=Path, default=HERE / 'results')
    args = parser.parse_args()
    review = (args.review or locate_review()).resolve()
    out = args.out.resolve()
    out.mkdir(exist_ok=True, parents=True)
    configure(review, out)
    sys.path.insert(0, str(env.UPSTREAM))

    d, genomes, abundance = env.load()
    ingredients = env.read(env.INPUTS / 'genome_traits.tsv', low_memory=False).set_index('mag')
    ogt = env.read(review / 'revision/inputs/predicted_ogt.tsv')
    ogt['mag'] = ogt.genome_id.str.removeprefix('eq__')
    traits = ingredients.join(ogt.set_index('mag').predicted_ogt_c).reindex(genomes)
    traits['size'] = np.log10(traits.size_bp / (traits.completeness / 100))
    traits['log_dt'] = np.log(traits.doubling_time_h)
    traits = traits.replace([np.inf, -np.inf], np.nan)
    phylos = [Phylo.read(env.INPUTS / n, 'newick') for n in ('bac120.tree', 'ar53.tree')]
    trees = [(tr, {t.name for t in tr.get_terminals()}) for tr in phylos]

    knots = np.quantile(d.groupby('site').transect_km.mean(), [0, .2, .4, .6, .8, 1])
    c = env.covariates(d, knots)
    groups = sorted(d.block.unique())
    assert groups == list(range(len(groups)))
    flips = np.array(list(itertools.product([1, -1], repeat=len(groups))))
    assert np.array_equal(flips[0], np.ones(len(groups)))
    rows, abs_t = [], []
    for axis in env.AXES:
        for record, t in run_one_axis(d, traits, trees, abundance, c, axis, flips, genomes):
            rows.append(record)
            abs_t.append(t)
    result = pd.DataFrame(rows)
    score = np.array(abs_t)
    primary = result.primary.to_numpy()
    result['block_flip_max_t_p'] = np.nan
    result['block_flip_bh_q'] = np.nan
    result.loc[primary, 'block_flip_max_t_p'] = (
        score[primary].max(0)[None, :] >= score[primary, 0][:, None] - 1e-10).mean(1)
    result.loc[primary, 'block_flip_bh_q'] = bh(result.loc[primary, 'block_flip_p'])
    result['block_flip_max_t_p_all16'] = (
        score.max(0)[None, :] >= score[:, 0][:, None] - 1e-10).mean(1)
    result['block_flip_bh_q_all16'] = bh(result.block_flip_p)

    prior = env.read(review / 'revision/environment/results/environment_genome_traits.tsv')
    prior = prior.loc[prior.model.eq('spline_residual')].set_index(['axis', 'outcome'])
    observed = result.set_index(['axis', 'outcome']).join(
        prior[['slope', 'ci_low', 'ci_high', 'p', 'q']].add_prefix('PIC_'))
    np.testing.assert_allclose(observed.slope, observed.PIC_slope, atol=1e-10)
    np.testing.assert_array_equal(observed.n_genomes, prior.n_genomes.reindex(observed.index))
    observed.reset_index().to_csv(out / 'environment_genome_traits_spatial_check.tsv', sep='\t', index=False)
    print(observed.reset_index().to_string(index=False), flush=True)


if __name__ == '__main__':
    main()
