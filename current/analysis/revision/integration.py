"""Recount same-direction hits, categories, adjusted tests and annotated applications."""
from pathlib import Path
import pandas as pd,numpy as np,re
from scipy.stats import false_discovery_control
o=Path(__file__).parent
def read(n):return pd.read_table(o/n)
a=read('biology/results/all_marker_calls.tsv.gz')
for k in ('RS','RD','DS','km'):
 m=read('transect/results/robust.tsv.gz' if k=='km' else f'batch/results/robust_full_{k}.tsv.gz')
 b=a[(a.variable==k)&(a.analysis=='same_batch')]
 assert set(b.family)==set(m.loc[m.three_tests,'family'])
 assert (b.set_index('family').screen_t*m.set_index('family').screen_t.reindex(b.family)>0).all()
t=read('biology/results/table2_functions.tsv')
patterns=read('biology/evidence/reported_function_groups.tsv').set_index('function').pattern.fillna('')
patterns['DUF421']=r'(?<![A-Za-z0-9_])DUF421(?![A-Za-z0-9_])'
for v in t.itertuples():
 h=a[(a.habitat==v.habitat)&(a.pfam.fillna('')+' | '+a.desc.fillna('')).str.contains(patterns[v.function])]
 assert [h[h.analysis==k].family.nunique() for k in ['original','same_batch']]==[v.original,v.same_batch]
for c in read('biology/results/figure3d_counts.tsv').itertuples():
 for k in ['original','same_batch']:
  q=a[(a.analysis==k)&(a.cog==c.cog)&(a['class']=='known function')&a.variable.isin(['RS','RD'])]
  assert [q[q.direction==d].family.nunique() for d in ['+','-']]==[getattr(c,k+'_root'),getattr(c,k+'_away')]
q=read('environment/results/environment_genome_traits_spatial_check.tsv')
for z,s in [(q,'_all16'),(q[q.primary],'')]:
 assert np.allclose(z.block_flip_p*64,np.round(z.block_flip_p*64))
 np.testing.assert_allclose(false_discovery_control(z.block_flip_p),z['block_flip_bh_q'+s])
x=read('context/actp_neighbour_occurrences.tsv')
print(x.groupby('family').pfam.agg(['size',lambda s:(s=='SSF').sum()]))
z=read('annotations/reconciled_families.tsv.gz').set_index('og')
c=read('../sorting_draft/results/neighbour_calls_by_family.tsv.gz').set_index('og')
c=c.rename(columns={'cls':'legacy_class'}).join(z[['release_unassigned','methods_unassigned','mapped_members','release_informative']],validate='1:1')
assert not c.release_unassigned.isna().any()
for name,f,s,total in [('permissive',1,.7,6178),('strict',2,.9,772)]:
 c[name]=c.release_unassigned&(c.f>=f)&(c.share>=s)
 assert c[name].sum()==total
from genera.audit import taxonomy_summary,carrier_summary,CARRIERS
tax,_=taxonomy_summary(lambda name,**kw:pd.read_table(o.parent/name,keep_default_na=False,**kw))
g=carrier_summary(o.parent/CARRIERS,tax,set(c.index))
g['all_carriers_assigned']=g.genus_unassigned_carriers.eq(0)
assert g.recounted_units_with_genome_fallback.eq(z.loc[g.index,'n_genera']).all()
assert g.index.is_unique and c.index.difference(g.index).empty
c=c.join(g[['assigned_genera','genus_unassigned_carriers','all_carriers_assigned']])
m=read('mask/independent.tsv').query('masked').groupby(['rule','category'])[['correct','calls']].sum()
for rule in ['permissive','strict']:
 u=m.loc[rule]
 c[rule+'_category_hidden_agreement']=c.pcat.map(u.correct/u.calls)
 c[rule+'_five_assigned_genera']=c[rule]&c.assigned_genera.ge(5)
 c[rule+'_all_genera_assigned']=c[rule]&c.all_carriers_assigned
tmp=o/'neighbour_calls_by_family.staging.gz'
c.to_csv(tmp,sep='\t',compression={'method':'gzip','mtime':0})
tmp.replace(o/'neighbour_calls_by_family.tsv.gz')
print('Passed all function rows, plotted counts, spatial adjustments and neighbour cohorts')
e=read('inputs/eastern_master_genes.tsv.gz')
g=read('products/evidence/master_products.tsv.gz')
assert len(e)==58767 and e.gene.is_unique and e.family.nunique()==289
u=e.groupby('family').size()
assert (z.loc[u.index,'members']==u).all()
overlap=g[g.family.isin(u.index)]
assert len(overlap)==10508
pd.testing.assert_frame_equal(e[e.family.isin(overlap.family)].sort_values('gene').reset_index(drop=True),overlap.sort_values('gene').reset_index(drop=True),check_dtype=False)
v=read('environment/results/conductivity_marker_audit.tsv').set_index('family')
assert v.master_family_covered.all() and set(v.index)==set(u.index)
w=read('environment/results/conductivity_matched_markers.tsv')
for label,b in w.groupby('scheme'):
 assert b.sodium_osmotic_family.nunique()==b.control_family.nunique()==len(b)==59
 assert set(b.sodium_osmotic_family)==set(v.index[v.target])
 assert v.loc[b.control_family,'ion_only_pool' if label=='ion_osmotic_only' else 'broad_clean_pool'].all()
f=read('biology/results/table2_taxa_source_rows.tsv.gz')
for row in read('biology/results/table2_taxa.tsv').itertuples():
 y=f[f.lineage==row.lineage]
 assert y[y.analysis=='original'].family.nunique()==row.original_all
 assert y[y.analysis=='same_batch'].family.nunique()==row.same_batch_all
print('Full eastern gene evidence, control eligibility and taxon counts checked')
# Keep the entire audit table separate from the high-evidence subset.
short=c[c.strict_all_genera_assigned & c.strict_category_hidden_agreement.ge(.75)].copy()
assert short.pcat.value_counts().to_dict()=={'C':18,'J':5,'Q':2}
assert not short.index.isin(a.loc[a.analysis.eq('original'),'family']).any()
short[['pcat','assigned_genera','f','share','strict_category_hidden_agreement']].to_csv(o/'neighbour_shortlist.tsv',sep='\t')
