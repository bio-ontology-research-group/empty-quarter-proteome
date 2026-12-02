#!/usr/bin/env python3
"""Summary of the benchmark simulations (rp_plant_sim.py): for every setting (number of planted families, share of
phylogenetic variance) and rule, the median over simulations of the number of families returned (summed over the
four habitat variables), of the planted families among them, of the share of planted families among the returned
families (purity) and of the share of testable planted families that were returned (recovery).
Usage: rp_sim_summary.py SUMMARY_TSV OUT_TSV"""
import sys, numpy as np, pandas as pd
S = pd.read_csv(sys.argv[1], sep='\t')
g = S.groupby(['nplant', 'lam', 'sim', 'rule']).agg(returned=('discoveries', 'sum'), true=('true', 'sum'), testable=('planted_tested', 'sum'), related=('false_related', 'sum')).reset_index()
g['purity'] = g.true / g.returned.where(g.returned > 0); g['recovery'] = g.true / g.testable.where(g.testable > 0)
O = g.groupby(['nplant', 'lam', 'rule']).agg(sims=('sim', 'size'), returned=('returned', 'median'), returned_max=('returned', 'max'), true=('true', 'median'),
                                             purity=('purity', 'median'), purity_lo=('purity', lambda x: x.quantile(.1)), purity_hi=('purity', lambda x: x.quantile(.9)),
                                             recovery=('recovery', 'median')).reset_index()
order = ['screen', 'tree', 'both', 'rp', 'rp_screen', 'rp_both', 'rpash', 'rpash_screen', 'rpash_both']
O['rule'] = pd.Categorical(O.rule, order); O = O.sort_values(['nplant', 'lam', 'rule'], ascending=[True, False, True])
O.to_csv(sys.argv[2], sep='\t', index=False, float_format='%.4g'); pd.set_option('display.width', 200); print(O.round(3).to_string(index=False))
