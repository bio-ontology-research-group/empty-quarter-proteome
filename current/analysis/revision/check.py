from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import false_discovery_control as bh
o=Path(__file__).parent
def read(n):return pd.read_csv(o/n,sep='\t')
def env(n):return read('environment/results/'+n)
q=env('qaidam_associations.tsv')
for key,v in q[q.tested].groupby(['mode','marker']):
 np.testing.assert_allclose(bh(v.p),v.q_tested_group)
 np.testing.assert_allclose(bh(v.wild_score_p),v.wild_score_q_tested_group)
 print(key,len(v),min(v.q_tested_group),sum(v.q_tested_group<.05))
a=env('environment_genome_traits.tsv')
np.testing.assert_allclose(bh(a.p),a.q)
z=env('environment_family_spatial_scan.tsv.gz')
for model,v in z.groupby('model'):
 v=v[v.p.notna()]
 print(model,len(v),bh(v.p).min())
 assert bh(v.p).min()>.05
c=read('annotations/heldout_categories.tsv').query("scheme=='lineage_and_family' and thresholds=='published'")
n=read('../sorting_draft/results/neighbour_calls_by_family.tsv.gz')
a=read('annotations/reconciled_families.tsv.gz')
n=n[n.og.isin(a.og[a.release_unassigned])]
for rule,cut,f in [('permissive',.7,1),('strict',.9,2)]:
 v=c[c.rule==rule].set_index('pcat')
 target=n[(n.f>=f)&(n.share>=cut)].pcat
 print(rule,len(target),(v.correct/v.called).loc[target].mean())
t=read('benchmarks/pair_baseline.tsv')
print(t.columns)
print('fold checks')
x=read('fitness/folds.tsv')
for row in read('fitness/summary.tsv').itertuples():
 y=x[(x.condition==row.condition)&(x.subset==row.subset)]
 assert y.n.sum()==row.n and y.positive.sum()==row.positive
 np.testing.assert_allclose((y.baseline-y.habitat).mean(),row.gain)
z=env('environment_phylogenetic_screen.tsv.gz')
for model,v in z.groupby('model'):
 for k in ['within','tree']:
  p=v['p_km_'+k]
  np.testing.assert_allclose(bh(p.fillna(1))[p.notna()],v.loc[p.notna(),'q_km_'+k+'_universe'],atol=1e-8)
 ok=(v.q_km_within_universe<.05)&(v.q_km_tree_universe<.05)&(v.t_km_tree*v.t_km_within>0)
 print(model,v[ok].groupby('axis').size().to_dict())
for row in read('benchmarks/gene_h1_s02.tsv').itertuples():
 v=pd.read_csv(o/'benchmarks/gene_h1_s02_candidates.tsv.gz',sep='\t')
 v=v[v.contrast==row.contrast]
 for bound,expect in [(1,row.three_at_least),(0,row.three_at_most)]:
  adj=bh(np.r_[v.p_rp,np.full(row.rp_eligible-len(v),bound)])[:len(v)]
  assert sum((adj<.05)&v.same_sign&v.both)==expect
print('null bounds checked')
print(t[t.h2==1].groupby(['nplant','replicate'])[['true','calls']].sum().groupby('nplant').median())
u=read('annotations/marker_annotation_evidence.tsv')
print(u[u.release_unassigned].groupby('named_pfam_or_specific_candidate_description').family.nunique())
import gzip
m=env('conductivity_matched_markers.tsv').query("scheme=='broad_primary'")
t=set();c=set()
goals=set(m.sodium_osmotic_family);ctrl=set(m.control_family)
ex=set((o/'../sorting_draft/inputs/excluded_genomes.txt').read_text().split())
with gzip.open(o/'../sorting_draft/inputs/og_by_species.tsv.gz','rt') as f:
 for row in f:
  fam,_,names=row.rstrip().split('\t')
  if fam in goals:t.update(names.split(','))
  if fam in ctrl:c.update(names.split(','))
print('genome overlap',len((t&c)-ex),len((t|c)-ex))
for pilot in (o/'benchmarks').glob('gene_h*_s*.tsv'):
 v=pd.read_csv(pilot.with_name(pilot.stem+'_candidates.tsv.gz'),sep='\t')
 for row in pd.read_csv(pilot,sep='\t').itertuples():
  y=v[v.contrast==row.contrast]
  for bound,expect in [(1,row.three_at_least),(0,row.three_at_most)]:
   adj=bh(np.r_[y.p_rp,np.full(row._asdict().get("rp_eligible",row._asdict().get("rp_prevalence_eligible"))-len(y),bound)])[:len(y)]
   assert sum((adj<.05)&y.same_sign&y.both)==expect
print('all pilots checked')
a=read('batch/results/robust_three_tests.tsv')
print(a.groupby('contrast').three_tests_lower_bound.sum())
x=read('batch/results/paired_examples_carrier_effects.tsv').query('exact')
y=read('paired.tsv').query('matched')
j=x.merge(y,left_on=['family','contrast'],right_on=['family','variable']);assert len(j)==44
np.testing.assert_allclose(j.points_x,j.points_y,atol=1e-8)
print('All 44 matched point estimates agree')
l=read('../sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz')
for name in ['ycii_sigma','actp_neighbour']:
 t=read('context/'+name+'_occurrences.tsv')
 z=l[l.focal_family.isin(t.focal_family)]
 k=['genome','contig','focal_index']
 z=z.merge(z[z.offset==0][k+['strand']],on=k,suffixes=('','_orig'))
 nxt=z[(z.offset==np.where(z.strand_orig.eq('+'),1,-1))&(z.strand==z.strand_orig)]
 if name=='ycii_sigma':assert nxt.eggnog_og.eq('COG4941').sum()==39
 else:assert list(nxt.family.value_counts().head(2))==[113,113]
