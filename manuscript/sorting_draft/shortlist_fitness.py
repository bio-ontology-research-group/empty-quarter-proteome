#!/usr/bin/env python3
"""Fitness Browser look-up for desert families (feasibility of reviewer request Fable 5b-4, and the shortlist examples).

Inputs
  FEBA_DB   feba.db of the Fitness Browser (https://fit.genomics.lbl.gov/cgi_data/feba.db, SQLite; tables Gene,
            SpecificPhenotype, Experiment, GeneFitness)
  HITS      DIAMOND blastp of family representatives against the Fitness Browser proteins (aaseqs), outfmt 6:
            qseqid sseqid pident length qlen slen evalue bitscore; sseqid = orgId:locusId
            (filters used: E <= 1e-5, identity >= 30%, query coverage >= 70%, up to 5 targets)
  CALLS     unassigned_calls.tsv: og, pcat, f, share, cls (neighbour calls of the function-unassigned families)
  FOCUS     comma-separated family ids for which every specific phenotype and the strongest fitness values of the best
            homologue are listed
  OUT_PREFIX
Outputs
  OUT_PREFIX_summary.txt          counts: families with a homologue, best homologue with >= 1 specific phenotype,
                                  by neighbour-call rule
  OUT_PREFIX_best_hits.tsv.gz     per family: best homologue, identity, number of specific phenotypes, their
                                  experiment groups and conditions
  OUT_PREFIX_focus.tsv            focus families: specific phenotypes and the 10 strongest |fitness| experiments of each
                                  of their homologues (all hits, not only the best)
Command used (Shaheen III, 2 Dec 2026):
  python3 shortlist_fitness.py feba.db hits.tsv unassigned_calls.tsv FAMS fb
No randomness.
"""
import sys, sqlite3, gzip
import pandas as pd

DB, HITS, CALLS, FOCUS, OUT = sys.argv[1:6]
FOC = [x for x in FOCUS.split(',') if x]
con = sqlite3.connect(DB)
H = pd.read_csv(HITS, sep='\t', header=None, names='q s pid len qlen slen e bits'.split())
H[['orgId', 'locusId']] = H.s.str.split(':', n=1, expand=True)
SP = pd.read_sql('SELECT sp.orgId, sp.locusId, sp.expName, e.expGroup, e.condition_1, e.expDescLong '
                 'FROM SpecificPhenotype sp JOIN Experiment e ON sp.orgId=e.orgId AND sp.expName=e.expName', con)
spg = SP.groupby(['orgId', 'locusId']).agg(n_specific=('expName', 'size'),
                                            groups=('expGroup', lambda x: ';'.join(sorted(set(x)))),
                                            conditions=('condition_1', lambda x: ';'.join(sorted(set(map(str, x))))[:300])).reset_index()
B = H.sort_values('bits', ascending=False).drop_duplicates('q').merge(spg, on=['orgId', 'locusId'], how='left')
B['n_specific'] = B.n_specific.fillna(0).astype(int)
G = pd.read_sql('SELECT orgId, locusId, sysName, gene, desc FROM Gene', con)
B = B.merge(G, on=['orgId', 'locusId'], how='left')
C = pd.read_csv(CALLS, sep='\t')
C['rule'] = 'any call'
B = B.merge(C, left_on='q', right_on='og', how='left')
B.to_csv(OUT + '_best_hits.tsv.gz', sep='\t', index=False)
lines = []
for lab, sel in (('any call', C.og), ('permissive (f>=1, share>=0.7)', C[(C.f >= 1) & (C.share >= .7)].og),
                 ('strict (f>=2, share>=0.9)', C[(C.f >= 2) & (C.share >= .9)].og)):
    s = set(sel); b = B[B.q.isin(s)]
    lines.append(f'{lab}: families {len(s)}, with Fitness Browser homologue {b.q.nunique()}, best homologue with >= 1 '
                 f'specific phenotype {(b.n_specific > 0).sum()}')
open(OUT + '_summary.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
rows = []
for f in FOC:
    for _, h in H[H.q == f].iterrows():
        g = G[(G.orgId == h.orgId) & (G.locusId == h.locusId)]
        desc = g.desc.iloc[0] if len(g) else '-'; sysn = g.sysName.iloc[0] if len(g) else '-'
        for _, r in SP[(SP.orgId == h.orgId) & (SP.locusId == h.locusId)].iterrows():
            rows.append(dict(family=f, orgId=h.orgId, locusId=h.locusId, sysName=sysn, desc=desc, pid=h.pid, kind='specific',
                             expName=r.expName, expGroup=r.expGroup, condition=r.condition_1, fit=None, t=None, expDesc=r.expDescLong))
        F = pd.read_sql('SELECT gf.expName, gf.fit, gf.t, e.expGroup, e.condition_1, e.expDescLong FROM GeneFitness gf '
                        'JOIN Experiment e ON gf.orgId=e.orgId AND gf.expName=e.expName WHERE gf.orgId=? AND gf.locusId=?',
                        con, params=(h.orgId, h.locusId))
        if len(F):
            F = F.reindex(F.fit.abs().sort_values(ascending=False).index).head(10)
            for _, r in F.iterrows():
                rows.append(dict(family=f, orgId=h.orgId, locusId=h.locusId, sysName=sysn, desc=desc, pid=h.pid, kind='top_fitness',
                                 expName=r.expName, expGroup=r.expGroup, condition=r.condition_1, fit=round(r.fit, 2), t=round(r.t, 1), expDesc=r.expDescLong))
pd.DataFrame(rows).to_csv(OUT + '_focus.tsv', sep='\t', index=False)
