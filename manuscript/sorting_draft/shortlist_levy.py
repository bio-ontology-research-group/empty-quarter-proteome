#!/usr/bin/env python3
"""Are root-adjacent habitat markers enriched for the plant-associated Pfam domains of Levy et al. 2018?

Levy et al. 2018 (Nat Genet 50:138, doi 10.1038/s41588-017-0012-9), Supplementary Data file
41588_2017_12_MOESM13_ESM.xlsx, sheet 'a. reproducible_PA_domains': 767 Pfam domains that were plant-associated (PA)
reproducibly across their tests and taxa; per taxon and test the cell is PA, NPA (non-plant-associated) or NS.
Two reference sets: 'all' (all 767 domains) and 'net PA' (more PA than NPA calls).

Our families: every family of habitat_tests_by_family.tsv.gz (tested in >= 20 species), with its Pfam architecture
(names mapped to accessions through Pfam-A.clans.tsv). A family 'hits' if any of its domains is in the reference set.
Marker sets (from habitat_marker_candidates.tsv.gz, three-test rule: screen and tree q < 0.05 and robust permutation
q < 0.05, same variable and sign; 'stable' adds site support >= 0.9):
  root_up   variable RS or RD, direction + (more frequent in species preferring root-adjacent soil)
  root_down variable RS or RD, direction - (more frequent in surface or subsurface soil than root-adjacent)
Null: 10,000 random sets of tested families of the same size drawn within bins of carrier number (deciles of
n_species), matching the bin counts of the marker set; empirical one-sided P for enrichment and depletion
((k+1)/(N+1)). Done once over all tested families and once over families with a Pfam domain only.

Usage: shortlist_levy.py LEVY_TSV PFAM_CLANS_TSV_GZ TESTS CANDIDATES OUT_TSV
Command used (2 Dec 2026): python3 shortlist_levy.py levy2018_reproducible_PA_domains.tsv Pfam-A.clans.tsv.gz \
  results/habitat_tests_by_family.tsv.gz results/habitat_marker_candidates.tsv.gz results/shortlist/levy_enrichment.tsv
Seed: numpy default_rng(20261202).
"""
import sys
import numpy as np, pandas as pd

LEVY, CLANS, TESTS, CAND, OUT = sys.argv[1:6]
rng = np.random.default_rng(20261202)
lv = pd.read_csv(LEVY, sep='\t')
calls = lv.iloc[:, 2:]
lv['nPA'] = (calls == 'PA').sum(1); lv['nNPA'] = (calls == 'NPA').sum(1)
lv['acc'] = lv.Pfam.str.replace('pfam', 'PF', regex=False)
ref = {'all': set(lv.acc), 'net_PA': set(lv[lv.nPA > lv.nNPA].acc)}
cl = pd.read_csv(CLANS, sep='\t', header=None, names=['acc', 'clan', 'clan_name', 'name', 'desc'])
name2acc = dict(zip(cl.name, cl.acc))
T = pd.read_csv(TESTS, sep='\t', usecols=['family', 'pfam', 'n_species'], low_memory=False).set_index('family')
dom = T.pfam.fillna('-').map(lambda s: set(name2acc[x] for x in s.split(',') if x in name2acc))
T['has_pfam'] = dom.map(len) > 0
T['bin'] = pd.qcut(T.n_species.rank(method='first'), 10, labels=False)
C = pd.read_csv(CAND, sep='\t')
three = C[(C.rp_q < 0.05) & (np.sign(C.rp_t) == np.sign(C.screen_t))]
sets = {}
for lab, d in (('three', three), ('stable', three[three.site_support >= 0.9])):
    r = d[d.variable.isin(['RS', 'RD'])]
    sets[f'{lab}_root_up'] = set(r[r.direction == '+'].family)
    sets[f'{lab}_root_down'] = set(r[r.direction == '-'].family) - sets[f'{lab}_root_up']
rows = []
for rk, rs in ref.items():
    hit = dom.map(lambda s: len(s & rs) > 0)
    for universe in ('all_tested', 'with_pfam'):
        U = T if universe == 'all_tested' else T[T.has_pfam]
        h = hit.loc[U.index].values
        idx_by_bin = {b: np.where(U.bin.values == b)[0] for b in range(10)}
        for sk, fs in sets.items():
            fs = [f for f in fs if f in U.index]
            obs = hit.loc[fs].mean() if fs else np.nan
            nb = U.loc[fs].bin.value_counts()
            null = np.zeros(10000)
            for i in range(10000):
                pick = np.concatenate([rng.choice(idx_by_bin[b], size=k, replace=False) for b, k in nb.items()])
                null[i] = h[pick].mean()
            rows.append(dict(reference=rk, reference_domains=len(rs), universe=universe, marker_set=sk,
                             n_families=len(fs), n_hit=int(hit.loc[fs].sum()), share_hit=round(obs, 4),
                             null_mean=round(null.mean(), 4), null_2_5=round(np.quantile(null, .025), 4),
                             null_97_5=round(np.quantile(null, .975), 4), ratio=round(obs / null.mean(), 3),
                             p_enriched=(np.sum(null >= obs) + 1) / 10001, p_depleted=(np.sum(null <= obs) + 1) / 10001))
R = pd.DataFrame(rows)
R.to_csv(OUT, sep='\t', index=False)
print(R.to_string(index=False))
