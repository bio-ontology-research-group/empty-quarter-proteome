#!/usr/bin/env python3
"""Sequence-dark class under one search definition. The class used in the analyses comes from the catalogue screen
(representatives searched against UniRef50 2026_01 with MMseqs2 at sensitivity 5.7, at most 5 target sequences;
dark = no match or best match below 30% identity). Here the representatives of all 125,798 families present in at
least 20 species were searched against the same UniRef50 release with the settings of the member-level search
(sensitivity 7.5, E-value at most 1e-3, at most 50 target sequences; dark = no match). Reported: transition table of
the original class against the representative and member-level results, by family size, and the classes of the
habitat markers.
Usage: dark_class_search.py RESULT_TABLE REPS20_BEST_TSV_GZ MEMBER_SEARCH_TSV OUT_PREFIX"""
import sys, numpy as np, pandas as pd
H = pd.read_csv(sys.argv[1], sep='\t', index_col=0, low_memory=False)
B = pd.read_csv(sys.argv[2], sep='\t', header=None, names=['family', 'n_hits', 'bits', 'pident', 'evalue', 'qcov']).set_index('family')
M = pd.read_csv(sys.argv[3], sep='\t').set_index('family')
H['rep_match'] = H.index.isin(B.index); H['rep_pident'] = B.pident.reindex(H.index); H['rep_bits'] = B.bits.reindex(H.index)
H['class_original'] = H.cls.map({'known function': 'assigned', 'match, no function': 'function-unassigned', 'no database match': 'sequence-dark'})
H['class_onesearch'] = np.where(~H.rep_match, 'sequence-dark', np.where(H.class_original == 'sequence-dark', 'function-unassigned (former dark)', H.class_original))
T = pd.crosstab(H.class_original, H.rep_match.map({True: 'representative matches', False: 'no representative match'}), margins=True)
print(T.to_string()); T.to_csv(sys.argv[4] + '_transition.tsv', sep='\t')
d = H[H.class_original == 'sequence-dark']; m = M.reindex(d.index)
sub = pd.DataFrame({'rep_match': d.rep_match, 'any_member_match': m.hit > 0, 'most_members_match': m.hit > 0.5})
t2 = sub.value_counts().reset_index(); print(t2.to_string(index=False)); t2.to_csv(sys.argv[4] + '_dark645.tsv', sep='\t', index=False)
print('dark, >=20 species:', len(d), 'representative matches:', int(d.rep_match.sum()), 'median identity', float(d.rep_pident.median()),
      '; no representative and no member match:', int((~sub.rep_match & ~sub.any_member_match).sum()))
mk = H.habitat_marker_any.astype(bool)
print('markers by original class:', H[mk].class_original.value_counts().to_dict())
print('markers by one-search class:', H[mk].class_onesearch.value_counts().to_dict())
x = H[mk & (H.class_original != 'sequence-dark')]; print('non-dark markers without a representative match in the new search:', int((~x.rep_match).sum()))
u = H[(H.class_original == 'function-unassigned')]; print('function-unassigned families >=20 species', len(u), 'without representative match', int((~u.rep_match).sum()))
H[['class_original', 'rep_match', 'rep_pident', 'rep_bits', 'class_onesearch']].to_csv(sys.argv[4] + '_by_family.tsv.gz', sep='\t', float_format='%.4g')
