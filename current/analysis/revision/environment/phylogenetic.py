"""Re-estimate genome-wide within-lineage/phylogenetic screens and proteome traits."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from Bio import Phylo
import numpy as np
import pandas as pd
from scipy import stats

from environment import HERE, REVIEW, UPSTREAM, INPUTS, FROZEN, OUT, PRIMARY, read
from qaidam import bh

sys.path.insert(0, str(UPSTREAM))
from robust_permutration import Tree

OGT = REVIEW / 'revision/inputs/predicted_ogt.tsv'
COV = ['completeness', 'contamination', 'size', 'log_dt']
VAR_LOOP = (
    "for key, col, ncol, nm in [('RS', 'RS_all', 'RS_all_n', 'root-adjacent vs surface'), "
    "('RD', 'RD_all', 'RD_all_n', 'root-adjacent vs subsurface'),"
)


def run_variant(source, argv, logfile):
    """Reuse the frozen test for one axis and retain full-precision values."""
    code = source.read_text()
    assert code.count(VAR_LOOP) == 1
    code = re.sub(r"for key, col, ncol, nm in \[\('RS'.+?\]:",
        "for key, col, ncol, nm in [('km', 'km_all', 'km_all_nsite', 'exposure')]:",
        code, count=1, flags=re.DOTALL)
    code = code.replace("float_format='%.4g'", "float_format='%.16g'")
    if source.name == 'habitat_markers.py':
        marker = "res['q_' + key] = qq"
        assert code.count(marker) == 1
        code = code.replace(marker, marker + "; pp = np.full(len(ogs), np.nan); pp[keep] = p; res['p_' + key] = pp")
    if source.name == 'sens_tree_markers_cov.py':
        marker = "res['q_' + key] = qq"
        assert code.count(marker) == 1
        code = code.replace(marker, marker + "; pvals = np.full(len(ogs), np.nan); pvals[idx] = p; res['p_' + key] = pvals")
        # The independent-contrast matrices are sparse. Use their sparse
        # representations for multiplication over all catalogue families.
        pattern = '    idx = np.where(tested)[0]'
        assert code.count(pattern) == 1
        code = code.replace(pattern, pattern + '\n    sparse_Ms = [sp.csr_matrix(M) for M in Ms]')
        pattern = 'np.vstack([M @ x for M, x in zip(Ms, Xt)])'
        assert code.count(pattern) == 1
        code = code.replace(pattern, 'np.vstack([M @ x for M, x in zip(sparse_Ms, Xt)])')
    with logfile.open('w') as f:
        subprocess.run([sys.executable, '-c', code, *map(str, argv)], check=True,
                       stdout=f, stderr=subprocess.STDOUT,
                       env={**os.environ, 'TREE_COVS': ','.join(COV)})


def trait_matches(traits, prefs):
    og = read(OGT)
    og['mag'] = og.genome_id.str.replace(r'^eq__', '', regex=True)
    og = og.loc[og.mag.isin(traits.index)]
    assert og.mag.is_unique
    t = traits.join(og.set_index('mag').predicted_ogt_c)
    trees = [Phylo.read(INPUTS / n, 'newick') for n in ('bac120.tree', 'ar53.tree')]
    tip_sets = [{x.name for x in tree.get_terminals()} for tree in trees]
    assert not tip_sets[0] & tip_sets[1]
    result = []
    for (axis, method), person in prefs.groupby(['axis', 'model']):
        tt = t.join(person.set_index('mag').preference)
        for outcome in ['acidic_excess', 'pi_median', 'frac_pi_lt5', 'predicted_ogt_c']:
            cov = COV + ['preference']
            valid = tt[[outcome] + cov].replace([np.inf, -np.inf], np.nan).dropna()
            cs = []
            n = 0
            for tree, tips in zip(trees, tip_sets):
                if len(tips & set(valid.index)) < 10:
                    continue
                tr = Tree(tree, set(valid.index))
                cs.append(tr.pic(valid.loc[tr.tipnames, cov + [outcome]].to_numpy())[0])
                n += len(tr.tipnames)
            contrast = np.vstack(cs)
            x, y = contrast[:, :-1], contrast[:, -1]
            beta, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
            residual = y - x @ beta
            df = len(y) - rank
            se = np.sqrt((residual @ residual / df) * np.linalg.pinv(x.T @ x)[-1, -1])
            lo, hi = beta[-1] + np.array([-1, 1]) * stats.t.ppf(.975, df) * se
            result.append(dict(axis=axis, model=method, outcome=outcome, n_genomes=n,
                slope=beta[-1], ci_low=lo, ci_high=hi, p=2 * stats.t.sf(abs(beta[-1] / se), df)))
    tab = pd.DataFrame(result)
    tab['q'] = bh(tab.p)
    tab.to_csv(OUT / 'environment_genome_traits.tsv', sep='\t', index=False)
    print(tab.to_string(index=False), flush=True)


def marker_screens(traits, prefs):
    results = []
    args = prefs.loc[prefs.axis.isin(PRIMARY)]
    for (axis, method), data in args.groupby(['axis', 'model']):
        with tempfile.TemporaryDirectory(prefix='phylo-', dir=HERE) as scratch:
            directory = Path(scratch)
            for name in ['og_by_species.tsv.gz', 'taxonomy_r232.tsv', 'bac120.tree', 'ar53.tree']:
                (directory / name).symlink_to(INPUTS / name)
            traits.reset_index().to_csv(directory / 'genome_traits.tsv', sep='\t', index=False)
            x = data[['mag', 'preference', 'sites']].rename(
                columns={'preference': 'km_all', 'sites': 'km_all_nsite'}).copy()
            x.loc[~x.mag.isin(traits.dropna(subset=COV).index), 'km_all'] = np.nan
            x.to_csv(directory / 'q4_species_pref.tsv', sep='\t', index=False)
            p0 = directory / 'within'
            p1 = directory / 'tree'
            key = f'{axis}_{method}'
            run_variant(UPSTREAM / 'habitat_markers.py',
                [directory, p0, '--cov', ','.join(COV), '--cov-both', '--perm', 0,
                 '--splits', 0], OUT / f'{key}_within_lineage.log')
            run_variant(UPSTREAM / 'sens_tree_markers_cov.py',
                [directory, INPUTS / 'bac120.tree', INPUTS / 'ar53.tree',
                 p0.with_suffix('.tsv.gz'), p1], OUT / f'{key}_tree.log')
            screen = read(p0.with_suffix('.tsv.gz')).set_index('og')
            phylo = read(p1.with_suffix('.tsv.gz'), index_col=0)
            joined = screen[['q_km', 'p_km', 't_km']].join(phylo, lsuffix='_within', rsuffix='_tree')
            joined['axis'] = axis
            joined['model'] = method
            results.append(joined.reset_index().rename(columns={'og': 'family'}))
    tab = pd.concat(results, ignore_index=True)
    frozen = set(read(FROZEN / 'shortlist/shortlist_stable_three_test.tsv').family)
    tab['stable_marker'] = tab.family.isin(frozen)
    catalogue = int(read(INPUTS / 'catalogue_counts.tsv', header=None, index_col=0).loc['families', 1])
    for method, z in tab.groupby('model'):
        # The original engines' within-axis q values remain available.
        # Adjust jointly across the two eligible exposures for each engine.
        for test in ('within', 'tree'):
            tab.loc[z.index, f'q_km_{test}_universe'] = bh(z[f'p_km_{test}'], planned=len(z))
            tab.loc[z.index, f'q_km_{test}_catalogue'] = bh(
                z[f'p_km_{test}'], planned=catalogue * len(PRIMARY))
    tab.to_csv(OUT / 'environment_phylogenetic_screen.tsv.gz', sep='\t', index=False)
    result = []
    for (axis, method), z in tab.groupby(['axis', 'model']):
        s = z.q_km_within.lt(.05)
        p = z.q_km_tree.lt(.05)
        agree = np.sign(z.t_km_within) == np.sign(z.t_km_tree)
        s_search = z.q_km_within_universe.lt(.05)
        p_search = z.q_km_tree_universe.lt(.05)
        s_cat = z.q_km_within_catalogue.lt(.05)
        p_cat = z.q_km_tree_catalogue.lt(.05)
        result.append(dict(axis=axis, model=method, within_tested=z.t_km_within.count(),
            tree_tested=z.t_km_tree.count(), within_q_lt_05=s.sum(), tree_q_lt_05=p.sum(),
            both_same_direction=(s & p & agree).sum(),
            both_same_direction_stable=(s & p & agree & z.stable_marker).sum(),
            both_same_direction_screen_universe=(s_search & p_search & agree).sum(),
            both_same_direction_screen_universe_stable=(s_search & p_search & agree & z.stable_marker).sum(),
            both_same_direction_catalogue=(s_cat & p_cat & agree).sum(),
            both_same_direction_catalogue_stable=(s_cat & p_cat & agree & z.stable_marker).sum()))
    summary = pd.DataFrame(result)
    summary.to_csv(OUT / 'environment_phylogenetic_summary.tsv', sep='\t', index=False)
    print(summary.to_string(index=False), flush=True)


def main():
    traits = read(INPUTS / 'genome_traits.tsv', low_memory=False).set_index('mag')
    excluded = set((INPUTS / 'excluded_genomes.txt').read_text().split())
    traits = traits.drop(index=list(excluded))
    with np.errstate(divide='ignore', invalid='ignore'):
        traits['size'] = np.log10(traits.size_bp / (traits.completeness / 100))
        traits['log_dt'] = np.log(traits.doubling_time_h)
    traits = traits.replace([np.inf, -np.inf], np.nan)
    p = read(OUT / 'species_preferences.tsv.gz')
    trait_matches(traits, p)
    marker_screens(traits, p)


if __name__ == '__main__':
    main()
