#!/usr/bin/env python3
"""Summary of the simulations with planted associations (plant_sim.py; results/planted_simulation_summary.tsv).

Per number of planted families, share of phylogenetic variance and rule (screen, tree, both; tree0 and both0 = tree
test with the search for Pagel's lambda extended down to 0.05): counts are summed over the four habitat variables in
each simulation, and the median over simulations is given for the families returned, the planted families among them,
their share of the returned families, the share of the testable planted families returned (recovery), the recovery of
the families planted with the larger effect (mean over variables of power_0.5), and the share of the returned
families that were not planted and have a Jaccard index of 0.3 or higher with a planted family.
Usage: plant_summary.py PLANTED_SIMULATION_SUMMARY OUT_TSV
No randomness."""
import sys, numpy as np, pandas as pd
S = pd.read_csv(sys.argv[1], sep='\t')
g = S.groupby(['nplant', 'lam', 'sim', 'rule']).agg(returned=('discoveries', 'sum'), planted=('true', 'sum'), testable=('planted_tested', 'sum'), other=('false', 'sum'),
                                                    related=('false_related', 'sum'), rec_small=('power_0.25', 'mean'), rec_large=('power_0.5', 'mean')).reset_index()
g['planted_share'] = g.planted / g.returned.where(g.returned > 0); g['recovery'] = g.planted / g.testable.where(g.testable > 0); g['related_share'] = g.related / g.other.where(g.other > 0)
O = g.groupby(['nplant', 'lam', 'rule']).agg(sims=('sim', 'size'), returned=('returned', 'median'), planted=('planted', 'median'), planted_share=('planted_share', 'median'),
                                             recovery=('recovery', 'median'), recovery_large_effect=('rec_large', 'median'), recovery_small_effect=('rec_small', 'median'),
                                             related_share=('related_share', 'median')).reset_index().round(3)
O.to_csv(sys.argv[2], sep='\t', index=False); pd.set_option('display.width', 250); print(O.to_string(index=False))
print('\nranges of the medians over the three numbers of planted families:')
for rule in ('both', 'screen', 'tree', 'both0'):
    for lam in sorted(O.lam.unique(), reverse=True):
        x = O[(O.rule == rule) & (O.lam == lam)]
        print(f'  {rule}, share {lam}: returned {x.returned.min():g}-{x.returned.max():g}; planted share {x.planted_share.min():.3f}-{x.planted_share.max():.3f}; recovery {x.recovery.min():.3f}-{x.recovery.max():.3f}; '
              f'large effect {x.recovery_large_effect.min():.3f}-{x.recovery_large_effect.max():.3f}; related share of the others {x.related_share.min():.3f}-{x.related_share.max():.3f}')
b = O[O.rule == 'both'].set_index(['nplant', 'lam']).returned; b0 = O[O.rule == 'both0'].set_index(['nplant', 'lam']).returned
print('\nmedian returned by both tests, lambda grid from 0.3 against from 0.05:'); print(pd.DataFrame({'both': b, 'both0': b0, 'equal': b == b0}).to_string())
