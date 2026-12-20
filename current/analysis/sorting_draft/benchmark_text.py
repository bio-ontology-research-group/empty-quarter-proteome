#!/usr/bin/env python3
"""Rows of the benchmark table and the benchmark counts quoted in the text, from the summary of rp_sim_summary.py.

Prints (1) the LaTeX rows of the supplementary benchmark table: per number of planted families and share of
phylogenetic variance, the median number of families returned, the share of planted families among them (%) and the
share of testable planted families returned (%), for the two-test rule (both), the permutation test (rp) and all
three tests (rp_both); (2) the largest number returned without planted families by each rule, over the benchmark
simulations and, for the two-test rule, over the null simulations of null_summary.tsv (shares 0, 0.5 and 1) as well; (3) the range of the
planted share and of the recovery of all three tests when the background follows the tree.
Usage: benchmark_text.py SIM_SUMMARY_BY_SETTING_TSV NULL_SUMMARY_TSV OBSERVED_TWO_TEST_FAMILIES > benchmark_text.txt
No randomness."""
import sys, pandas as pd
B = pd.read_csv(sys.argv[1], sep='\t'); N = pd.read_csv(sys.argv[2], sep='\t'); OBS = int(sys.argv[3])
num = lambda x: '%g' % x
pct = lambda x: '--' if pd.isna(x) else '%.0f' % (100 * x)
print('== table rows: planted, share, then returned / planted % / recovered % for both, rp, rp_both')
for (n, l), g in B.groupby(['nplant', 'lam'], sort=False):
    g = g.set_index('rule'); cells = [num(n), num(l)]
    for r in ('both', 'rp', 'rp_both'):
        cells += [num(g.at[r, 'returned']), '--' if n == 0 else pct(g.at[r, 'purity']), '--' if n == 0 else pct(g.at[r, 'recovery'])]
    print(' & '.join(cells) + ' \\\\' + f'   % simulations {int(g.sims.min())}')
Z = B[B.nplant == 0].groupby('rule').returned_max.max()
print('\n== without planted families, largest number returned in a benchmark simulation (summed over the variables)')
for r in ('screen', 'tree', 'both', 'rp', 'rp_both', 'rpash', 'rpash_both'):
    if r in Z.index: print(f'{r}\t{num(Z[r])}')
m = N[[c for c in N.columns if c.startswith('both_')]].sum(axis=1).max(); top = max(m, Z.get('both', 0))
print(f'two-test rule, null simulations of shares 0, 0.5 and 1 ({len(N)} simulations): largest {num(m)} (shares 0.9 and 0.95: nulls/habitat_null_summary.tsv)')
print(f'two-test rule, largest over both sets: {num(top)} = {100 * top / OBS:.1f}% of the {OBS} observed families')
P = B[(B.nplant > 0) & (B.lam == 1)].set_index(['rule', 'nplant'])
print('\n== planted families, background following the tree (share 1)')
for r in ('both', 'rp', 'rp_both'):
    if r not in P.index.get_level_values(0): continue
    x = P.loc[r]; print(f'{r}: planted share {pct(x.purity.min())} to {pct(x.purity.max())}%, recovery {pct(x.recovery.min())} to {pct(x.recovery.max())}%')
print('\n== purer of the two (two-test rule against permutation test) per setting with planted families')
for (n, l), g in B[B.nplant > 0].groupby(['nplant', 'lam'], sort=False):
    g = g.set_index('rule'); print(f'{num(n)}\t{num(l)}\tboth {pct(g.at["both", "purity"])}\trp {pct(g.at["rp", "purity"])}\trp_both {pct(g.at["rp_both", "purity"])}')
