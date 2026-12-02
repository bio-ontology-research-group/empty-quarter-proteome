#!/usr/bin/env python3
"""Named protein functions among the habitat markers, by habitat direction (second half of the table on the biology
of the markers). Habitat markers = two-test candidates supported by the robust permutation test with the same sign.
Directions: root-adjacent (more frequent beside roots in either root contrast), away from roots, subsurface, surface,
east, west. A marker family is counted once per direction. Functions are groups of Pfam domains or product names,
matched as regular expressions in the Pfam architecture and the product description (table GROUPS below).
Usage: marker_function_groups.py CANDIDATES OUT.tsv
Command used: python3 marker_function_groups.py results/habitat_marker_candidates.tsv.gz results/marker_biology/marker_function_groups.tsv
"""
import sys, numpy as np, pandas as pd
GROUPS = [
 ('Flagellum and motor', r'Flg|Fli[A-Z]|[Ff]lagell|MotA|MotB'),
 ('RND efflux pump components', r'ACR_tran|MMPL|HlyD|OEP'),
 ('TonB-dependent receptors', r'TonB_dep_Rec'),
 ('Siderophore ABC permeases (FecCD)', r'FecCD'),
 ('Short-chain dehydrogenases', r'adh_short'),
 ('Aldo-keto reductases', r'Aldo_ket_red'),
 ('Glyoxalase-fold proteins', r'Glyoxalase'),
 ('Sigma-70 factors', r'Sigma70'),
 ('AraC regulators', r'HTH_18|AraC'),
 ('LysR regulators', r'LysR'),
 ('Cytochromes P450', r'p450'),
 ('Sodium:proton exchangers', r'Na_H_Exchanger|Na H antiporter|Na_H_antiport'),
 ('Mrp antiporter and complex I membrane subunits', r'Proton_antipo|PhaG_MnhG|MrpF|MNHE|MnhB|Oxidored_q'),
 ('Sodium:calcium exchangers', r'Na_Ca_ex'),
 ('BCCT transporters of compatible solutes', r'BCCT'),
 ('Cytochromes c', r'Cytochrom_C|Cytochrome c|Cytochrome_C'),
 ('Mechanosensitive channels', r'MS_channel'),
 ('Potassium uptake (Trk, Kdp)', r'TrkA|TrkH|KdpA|Kdp'),
 ('Vitamin K epoxide reductase family', r'VKOR'),
 ('DUF421', r'DUF421'),
 ('ABC permeases of binding-protein-dependent uptake', r'BPD_transp'),
 ('[NiFe]-hydrogenase subunit and maturation', r'NiFe|Hyp[CDF]|HupF'),
 ('PfkB sugar kinases', r'PfkB'),
 ('Glycoside hydrolases', r'Glyco_hydro'),
 ('Catalases', r'[Cc]atalase'),
]
d = pd.read_csv(sys.argv[1], sep='\t')
d = d[(d.rp_q < 0.05) & (np.sign(d.rp_t) == np.sign(d.screen_t))].copy()
m = {('RS', '+'): 'root-adjacent', ('RD', '+'): 'root-adjacent', ('RS', '-'): 'away from roots', ('RD', '-'): 'away from roots',
     ('DS', '+'): 'subsurface', ('DS', '-'): 'surface', ('km', '+'): 'east', ('km', '-'): 'west'}
d['direction_group'] = [m[(v, s)] for v, s in zip(d.variable, d.direction)]
d['txt'] = d.pfam.fillna('') + ' | ' + d.desc.fillna('')
u = d.drop_duplicates(['family', 'direction_group'])
cols = ['root-adjacent', 'away from roots', 'subsurface', 'surface', 'east', 'west']
rows = [dict(function='all markers', pattern='', **u.direction_group.value_counts().reindex(cols, fill_value=0).to_dict())]
for name, pat in GROUPS:
    c = u[u.txt.str.contains(pat)].direction_group.value_counts().reindex(cols, fill_value=0)
    rows.append(dict(function=name, pattern=pat, **c.to_dict()))
pd.DataFrame(rows)[['function'] + cols + ['pattern']].to_csv(sys.argv[2], sep='\t', index=False)
