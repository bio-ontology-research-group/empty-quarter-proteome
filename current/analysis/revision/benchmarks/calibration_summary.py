#!/usr/bin/env python3
"""Summarise the gene-null pilots and a fixed observed-P-cutoff sensitivity."""
import re

import pandas as pd

from precision import HERE, SOURCE, VARS


def main():
    rp = pd.read_csv(SOURCE / 'results/rp_real.tsv.gz', sep='\t')
    cutoff = {k: rp.loc[rp[f'q_{k}'] < .05, f'p_{k}'].max() for k in VARS}
    summaries = []
    for path in sorted(HERE.glob('gene_h*_s*.tsv')):
        h, seed = map(float, re.fullmatch(r'gene_h([0-9.]+)_s([0-9]+)', path.stem).groups())
        data = pd.read_csv(path, sep='\t')
        cand = pd.read_csv(path.with_name(path.stem + '_candidates.tsv.gz'), sep='\t')
        # Fixed observed cutoffs serve as a sensitivity check of the permutation
        # component, separate from the bounds on null-specific BH.
        cand['fixed_rp_p_cutoff'] = cand.contrast.map(cutoff)
        cand['fixed_rp_pass'] = (cand.p_rp <= cand.fixed_rp_p_cutoff) & cand.same_sign
        count = cand.loc[cand.both].groupby('contrast').fixed_rp_pass.sum()
        data['three_at_fixed_rp_cutoff'] = data.contrast.map(count).fillna(0).astype(int)
        data['fixed_rp_p_cutoff'] = data.contrast.map(cutoff)
        summaries.append(data.assign(gene_heritability=h, replicate=int(seed)))
    if not summaries:
        raise SystemExit('No completed gene-null results')
    data = pd.concat(summaries, ignore_index=True)
    data.to_csv(HERE / 'gene_null_pilots.tsv', sep='\t', index=False)
    col = ['pairs', 'three_at_least', 'three_at_most', 'three_at_fixed_rp_cutoff',
           'matched_pairs', 'matched_three_at_least', 'matched_three_at_most']
    data.groupby(['gene_heritability', 'replicate'])[col].sum().to_csv(HERE / 'gene_null_pilot_totals.tsv', sep='\t')


if __name__ == '__main__':
    main()
