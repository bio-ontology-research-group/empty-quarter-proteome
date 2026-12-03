#!/usr/bin/env python3
"""Check of the neighbour categories of function-unassigned families against published mutant phenotypes.

Input: results/shortlist/fitness_best_hits.tsv.gz (shortlist_fitness.py): per function-unassigned family with a
neighbour call, its best homologue among the Fitness Browser proteins (Price et al. 2018; DIAMOND blastp --sensitive,
E <= 1e-5, identity >= 30%, query coverage >= 70%) and the experiment groups of the specific phenotypes of that homologue.
Rule fixed before looking at the result: a neighbour category of COG class Metabolism (C, E, F, G, H, I, P, Q) predicts
a specific phenotype in a nutrient condition (experiment groups carbon source, nitrogen source, nutrient, nutrient
dropout, respiratory growth, anaerobic, and their variants); every other category predicts a specific phenotype in
another condition (stress, pH, motility, survival, host and community experiments). Families whose homologue has
specific phenotypes in both kinds of condition are counted separately (mixed) and left out of the agreement.
Agreement is compared with the value expected from the margins (calls and phenotypes independent), with a Fisher exact
test and with a 95% interval from 10,000 bootstrap draws of families (seed 20261203).
Usage: shortlist_fitness_agreement.py FITNESS_BEST_HITS OUT_TSV"""
import sys, numpy as np, pandas as pd
from scipy.stats import fisher_exact
B = pd.read_csv(sys.argv[1], sep='\t'); B = B[(B.cls == 'match but no function') & (B.n_specific > 0)]
MET = set('CEFGHIPQ'); NUT = ('carbon source', 'nitrogen source', 'nutrient', 'respiratory growth', 'anaerobic')
def kind(g):
    k = {any(x.startswith(n) for n in NUT) for x in g.split(';')}
    return 'mixed' if len(k) == 2 else ('nutrient' if True in k else 'other')
B['phen'] = B.groups.map(kind); B['met'] = B.pcat.isin(MET); rng = np.random.default_rng(20261203); rows = []
for rule, m in (('permissive', (B.f >= 1) & (B.share >= 0.7)), ('strict', (B.f >= 2) & (B.share >= 0.9))):
    x = B[m]; y = x[x.phen != 'mixed']; a = (y.met == (y.phen == 'nutrient')).to_numpy()
    p, q = y.met.mean(), (y.phen == 'nutrient').mean(); exp = p * q + (1 - p) * (1 - q)
    t = pd.crosstab(y.met, y.phen == 'nutrient').reindex(index=[True, False], columns=[True, False], fill_value=0)
    bs = [a[rng.integers(0, len(a), len(a))].mean() for _ in range(10000)]
    rows.append(dict(rule=rule, families_with_specific_phenotype=len(x), mixed=int((x.phen == 'mixed').sum()), compared=len(y),
                     metabolism_call_nutrient=int(t.loc[True, True]), metabolism_call_other=int(t.loc[True, False]),
                     other_call_nutrient=int(t.loc[False, True]), other_call_other=int(t.loc[False, False]),
                     agreement=round(a.mean(), 3), ci_low=round(np.quantile(bs, 0.025), 3), ci_high=round(np.quantile(bs, 0.975), 3),
                     expected=round(exp, 3), odds_ratio=round(fisher_exact(t.values)[0], 2), fisher_p=float('%.3g' % fisher_exact(t.values)[1]),
                     median_identity=round(y.pid.median(), 1)))
O = pd.DataFrame(rows); O.to_csv(sys.argv[2], sep='\t', index=False); print(O.T.to_string())
