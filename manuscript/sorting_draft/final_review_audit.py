"""Verify final-review classifications and rendered table semantics from inputs."""
import gzip,json,sys
from pathlib import Path
import pandas as pd
R=Path(sys.argv[1]); I=R.parent/'inputs'
H=pd.read_csv(R/'habitat_tests_by_family.tsv.gz',sep='\t'); u=H[H.cls.fillna('not classified')=='not classified']
print('UNCLASSIFIED',len(u))
A=pd.read_csv(I/'og_annot.tsv.gz',sep='\t',dtype=str);A.columns=['og','dark','n_genera','cog','ko','pfam','desc0','desc']
tax=pd.read_csv(I/'taxonomy_r232.tsv',sep='\t').set_index('genome').canonical_gtdb_r232_classification
wanted=set(u.family);counts={}
with gzip.open(I/'og_by_species.tsv.gz','rt') as f:
 for line in f:
  fam,_,species=line.rstrip('\n').split('\t')
  if fam in wanted:
   genera={tax[g].split(';')[5] for g in species.split(',')}
   assert 'g__' not in genera, (fam, genera)
   counts[fam]=len(genera)
assert set(counts)==wanted
assert set(counts.values())=={1},set(counts.values())
print('UNCLASSIFIED_SINGLE_GENUS',len(counts))
assert not u.family.isin(A.og).any()
print('UNCLASSIFIED_IN_ANNOTATION',sum(u.family.isin(A.og)))
T=pd.read_csv(R/'missed_homologue_thermoplasmatota_model_unexplained_genes.tsv',sep='\t');print('DETECTION_MAX',T.prob_detection_failure.max(),len(T))
L=pd.read_csv(R/'shortlist/shortlist_unassigned_literature.tsv',sep='\t');S=pd.read_csv(R/'shortlist/shortlist_stable_three_test.tsv',sep='\t');S=S[S['class']=='match, no function']
lines=(R/'generated/shortlist_rows.tex').read_text().splitlines(); assert len(lines)==len(S)
for (_,r),line in zip(S.iterrows(),lines):
 domains=L.set_index('family').loc[r.family,'pfam_tigrfam_2026']
 if domains.startswith('none'):continue
 for part in domains.split(','):
  name=part.strip().split()[0].replace('_',r'\_')
  assert name in line,(domains,line)
print('DOMAIN_NAMES_PRESERVED',len(lines),'association rows',sum(L.pfam_tigrfam_2026.str.contains(',')),'multi-domain families')
sens=(R/'generated/sensitivity_rows.tex').read_text().splitlines()
assert all(sens[i].split('&')[1].strip()=='--' for i in [4,5,6]);assert 'detected-species reference' in sens[2]
print('SENSITIVITY_LABELS_PASS')
print('FROZEN_HEADLINES',json.loads((R/'revision_counts.json').read_text())['three'])
