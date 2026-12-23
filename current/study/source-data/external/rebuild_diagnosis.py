"""How the 317 root versus subsurface markers behave in the rebuilt screen.

python3 rebuild_diagnosis.py [robust_full_RD.tsv.gz]
With the path of the rebuilt screen's table (analysis/revision/batch/rebuild in the package) the script
first writes clean_original.tsv, the rebuilt statistics of the 317 markers, and clean_power.tsv, the sites, visits,
libraries and genomes of both screens (screen_genomes: species of the unrestricted screen). It then writes
clean_diagnosis.tsv. Run controls.py first: the main carrier phylum of each marker comes from controls_pairs.tsv.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
here = Path(__file__).resolve().parent
m = pd.read_table(here / 'eq_markers.tsv').set_index('family')
if len(sys.argv) > 1:
    r = pd.read_table(sys.argv[1]).set_index('family')
    cols = ['screen_t', 'screen_q', 'tree_t', 'tree_q', 't', 'p', 'q', 'three_tests']
    m[['t_RD', 't_RD_tree']].join(r[cols], how='left').to_csv(here / 'clean_original.tsv', sep='\t')
    pw = pd.read_table(Path(sys.argv[1]).parent / 'matched_preferences_summary.tsv')
    full = pd.read_table(Path(sys.argv[1]).parent.parent / 'results' / 'matched_preferences_summary.tsv')
    pw['screen_genomes'] = full.set_index('contrast').original_genomes.reindex(pw.contrast).to_numpy()
    pw.to_csv(here / 'clean_power.tsv', sep='\t', index=False)
j = pd.read_table(here / 'clean_original.tsv').set_index('family')
t = j.dropna(subset=['screen_t']).copy()
s = np.sign(t.t_RD)
same = (np.sign(t.screen_t) == s) & (np.sign(t.tree_t) == s) & (np.sign(t.t) == s)
kept = t.three_tests.astype(bool)
rows = [('markers', len(j)), ('eligible_in_rebuild', len(t)), ('same_direction_three_tests', int(same.sum())),
        ('correlation_first_test', round(float(np.corrcoef(t.t_RD, t.screen_t)[0, 1]), 2)),
        ('median_abs_first_original', round(float(t.t_RD.abs().median()), 2)),
        ('median_abs_first_rebuilt', round(float(t.screen_t.abs().median()), 2)),
        ('median_abs_tree_original', round(float(t.t_RD_tree.abs().median()), 2)),
        ('median_abs_tree_rebuilt', round(float(t.tree_t.abs().median()), 2)),
        ('nominal_first_test', int(((t.screen_t * s) > 1.96).sum())),
        ('fdr_first_test', int((t.screen_q < .05).sum())), ('fdr_tree_test', int((t.tree_q < .05).sum())),
        ('fdr_permutation_test', int((t.q < .05).sum())), ('retained', int(kept.sum()))]
sp = pd.read_table(here / 'species_permutation_by_family.tsv').query('contrast=="marker"').set_index('family')
c = sp.join(pd.DataFrame({'kept': kept, 'same': same}), how='inner')
for name, g in [('retained', c[c.kept]), ('below_threshold_same_direction', c[~c.kept & c.same])]:
    rows += [(f'china_{name}_testable', len(g)), (f'china_{name}_agree', int((g.signed_slope > 0).sum())),
             (f'china_{name}_median_slope', round(float(g.signed_slope.median()), 3))]
from scipy.stats import spearmanr
c['agree'] = c.signed_slope > 0
rows += [('china_not_retained_testable', int((~c.kept).sum())), ('china_not_retained_agree', int(c[~c.kept].agree.sum())),
         ('china_strength_agreement_spearman', round(float(spearmanr(c.join(j.t_RD).t_RD.abs(), c.signed_slope)[0]), 2))]
ph = pd.read_table(here / 'controls_pairs.tsv').query('pairing=="nearest_chinese_carrier_count"').set_index('marker').main_phylum
c['phylum'] = ph.reindex(c.index).str.replace('p__', '')
for p in ['Actinomycetota', 'Pseudomonadota']:
    for name, g in [('retained', c[c.kept & (c.phylum == p)]), ('not_retained', c[~c.kept & (c.phylum == p)])]:
        rows += [(f'china_{name}_{p}_testable', len(g)), (f'china_{name}_{p}_agree', int(g.agree.sum()))]
pd.DataFrame([(k, str(v)) for k, v in rows], columns=['quantity', 'value']).to_csv(here / 'clean_diagnosis.tsv', sep='\t', index=False)
print(pd.DataFrame(rows).to_string(index=False, header=False))
