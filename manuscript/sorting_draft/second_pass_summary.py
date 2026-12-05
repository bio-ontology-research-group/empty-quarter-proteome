#!/usr/bin/env python3
"""Recompute the second-review denominators, split checks and batch footprint."""
import json, sys, gzip
from pathlib import Path
import numpy as np
import pandas as pd
I,R=map(Path,sys.argv[1:]); out=R/'second_pass';out.mkdir(exist_ok=True)
Q=pd.read_csv(I/'q4_species_pref.tsv',sep='\t').set_index('mag')
excluded=set((I/'excluded_genomes.txt').read_text().split())
cols=[c for c in Q if c.startswith(('RS_','RD_','DS_','km_')) and not c.endswith(('_n','_nsite'))]
if Q.loc[Q.index.intersection(excluded),cols].notna().any().any(): raise ValueError('Excluded genome has a preference or split estimate')
Q=Q.drop(index=list(excluded),errors='ignore');n={}
for k in ['RS','RD','DS']:
 q=Q.loc[(Q[[k+'_A_n',k+'_B_n']]>=5).all(axis=1),[k+'_A',k+'_B']].dropna()
 n[k+'_split_species']=len(q);n[k+'_split_correlation']=round(q.corr().iloc[0,1],2)
 q=Q.loc[Q[k+'_all_n']>=10,k+'_all'].dropna()
 n[k+'_preference_species']=len(q);n[k+'_tenfold_species']=int((q.abs()>1).sum())
n['split_correlation_low']=min(n[k+'_split_correlation'] for k in ['RS','RD','DS'])
n['split_correlation_high']=max(n[k+'_split_correlation'] for k in ['RS','RD','DS'])
q=Q.loc[(Q[['km_odd_nsite','km_even_nsite']]>=5).all(axis=1),['km_odd','km_even']].dropna()
n['campaign_species']=len(q);n['campaign_correlation']=round(q.corr().iloc[0,1],2)
H=pd.read_csv(R/'habitat_tests_by_family.tsv.gz',sep='\t')
screen=(H[['q_'+k for k in ['RS','RD','DS','km']]]<.05).any(axis=1)
h=H[screen & H.cls.isin(['known function','match, no function'])]
n['crosswalk_screen_denominator']=len(h)
n['crosswalk_screen_disagreements']=int(((h.cls=='match, no function') != (h.class_release=='unassigned')).sum())
n['crosswalk_screen_agreement_pct']=round(100*(1-n['crosswalk_screen_disagreements']/len(h)),1)
B=pd.read_csv(R/'batch_preferences_batch.tsv',sep='\t')
n['batch_correlation_low']=round(float(B.r_within_batch_vs_published.min()),2)
n['batch_correlation_high']=round(float(B.r_within_batch_vs_published.max()),2)
D=pd.read_csv(I/'design.tsv',sep='\t',low_memory=False)
D=D[D.included.astype(str).str.lower().isin(['true','1']) & D.compartment.isin(['Surface','Deep','RootAdjacent'])].copy()
L=pd.read_csv(I/'library_batches.tsv',sep='\t');L=L[(L.assay=='shotgun')&(~L.is_control.astype(bool))].drop_duplicates('library_id')
L['ext']=L.extraction_kit.fillna('not recorded');L['lib']=L.library_kit.fillna('not recorded');L['run']=L.run_number.astype('Int64').astype(str).replace('<NA>','unknown')
D=D.merge(L[['library_id','ext','lib','run']],left_on='sample_id',right_on='library_id',how='left');D[['ext','lib','run']]=D[['ext','lib','run']].fillna('not recorded')
D['batch']=D.ext+' | '+D.lib+' | run '+D.run
foot=D.groupby('batch').agg(libraries=('sample_id','size'),sites=('site','nunique'),unknown_kit=('ext',lambda x:bool((x=='not recorded').any())))
foot=foot.sort_values(['libraries','batch'],ascending=[False,True]);foot.to_csv(out/'batch_footprint.tsv',sep='\t')
n['transect_batch_libraries']=int(foot.iloc[0].libraries);n['transect_batch_sites']=int(foot.iloc[0].sites)
known=foot[~foot.unknown_kit]
if known.index[0]!=foot.index[0]:raise ValueError('The two batch restrictions choose different transect batches')
C=pd.read_csv(R/'habitat_marker_candidates.tsv.gz',sep='\t');C=C[(C.rp_q<.05)&(np.sign(C.rp_t)==np.sign(C.screen_t))]
carriers={}; wanted=set(C.family)
with gzip.open(I/'og_by_species.tsv.gz','rt') as f:
 for line in f:
  fam,_,s=line.rstrip('\n').split('\t')
  if fam in wanted:carriers[fam]=set(s.split(','))
affected={f for f,s in carriers.items() if s&excluded}
n['catalogue_markers_with_excluded_carrier']=len(affected)
n['catalogue_stable_with_excluded_carrier']=C[(C.site_support>=.9)&C.family.isin(affected)].family.nunique()
pd.DataFrame([{'family':f,'catalogue_carriers':len(carriers[f]),'soil_carriers':len(carriers[f]-excluded)} for f in sorted(affected)]).to_csv(out/'catalogue_carrier_audit.tsv',sep='\t',index=False)
REPRO=Path(__file__).resolve().parents[2]/'reproducibility'
mono=pd.read_csv(REPRO/'exported_repertoire_20261111/structures/results/per_family_monomer_metrics.tsv',sep='\t')
mono=mono[mono.in_981.astype(bool)]
n['structure_total']=len(mono)
n['structure_modelled']=int(mono.modelled.sum())
unmodelled=mono.loc[~mono.modelled, 'not_modelled_reason']
if not unmodelled.isin(['no_usable_representative_T5_partial_ORF','longer_than_2500_residues']).all():
 raise ValueError('Unmodelled structure families have an unexpected exclusion reason')
n['structure_partial_orf']=int(unmodelled.eq('no_usable_representative_T5_partial_ORF').sum())
n['structure_over_length']=int(unmodelled.eq('longer_than_2500_residues').sum())
n['structure_length_limit']=2500
# Count retained primary markers directly from per-marker sensitivity membership.
a=pd.read_csv(R/'sensitivity/revision_membership.tsv.gz',sep='\t')
a=a[a.setting=='within_batch']
for group,ks in [('compartment',['RS','RD','DS']),('transect',['km'])]:
 x=a[a.variable.isin(ks) & a.returned_two]
 n['matched_batch_'+group]=int(x.family.nunique())
 n['matched_batch_'+group+'_stable']=int(x.loc[x.stable,'family'].nunique())
n['structure_short']=int((mono.modelled & (mono.n_res<100)).sum())
n['structure_below_confidence']=int((mono.modelled & (mono.n_res>=100) & (mono.mean_plddt<.70)).sum())
n['structure_confident']=int(mono.qualified.sum())
n['structure_known_fold']=int((mono.qualified & (mono.afdb_match|mono.pdb_match)).sum())
if n['structure_modelled'] != n['structure_short']+n['structure_below_confidence']+n['structure_confident']:raise ValueError('Structure outcomes fail closure')
ext=pd.read_csv(REPRO/'external_export_20261110/results/per_genome_all_genes.tsv',sep='\t')
orders=set(ext.loc[ext.cohort_short=='eq','tax_order'])-{'o__','missing','none'}
ref=ext[(ext.cohort_short=='external247')&ext.tax_order.isin(orders)].copy()
ref[['genome_id','resource','tax_order','study_accession']].to_csv(out/'external_reference_subset.tsv',sep='\t',index=False)
n['external_reference_subset']=len(ref)
pop=pd.read_csv(R/'population_gene_summary.tsv',sep='\t').set_index('contrast').loc['all']
for c,k in [('inferred_share','gene_share_pct'),('ci_low','gene_share_low_pct'),('ci_high','gene_share_high_pct')]:n[k]=round(100*pop[c],1)
(out/'numbers.json').write_text(json.dumps({k:float(v) if isinstance(v,np.floating) else int(v) if isinstance(v,np.integer) else v for k,v in n.items()},indent=2)+'\n')
print(json.dumps(n,indent=2,default=int))
