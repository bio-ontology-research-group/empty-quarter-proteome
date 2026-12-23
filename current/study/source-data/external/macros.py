"""Write the numbers of the Northwest China comparison for the manuscript, and the rows of Supplementary Table S22."""
from pathlib import Path
import pandas as pd
here=Path(__file__).resolve().parent
o=pd.read_table(here/'followup.tsv').set_index(['genomes','families','contrast'])
c=pd.read_table(here/'contrasts.tsv').set_index(['genomes','subset','contrast','degrees'])
t=pd.read_table(here/'family_results.tsv');s=pd.read_table(here/'followup_summary.tsv',header=None,index_col=0)[1]
p=pd.read_table(here/'candidate_pairs.tsv');e=pd.read_table(here/'exclusions.tsv')
def pv(x):
 m,ex=f'{x:.1e}'.split('e');return (f'{float(m):g}\\times ' if float(m)!=1 else '')+f'10^{{{int(ex)}}}' if x<1e-3 else f'{x:.2g}'
def pp(x):return f'{100*x:.2f}'
M={}
for g,gs in [('full','A'),('no_ani95','B'),('no_detected_similarity','C'),('distinct_label_only','D'),('no_similarity_distinct_label','E')]:
 for fam,fs in [('all','all'),('root_associated','root'),('subsurface_associated','sub')]:
  for con,cs in [('marker','M'),('control','C'),('minus_control','X')]:
   r=o.loc[(g,fam,con)];k=gs+fs+cs
   M[k+'pos']=int(r.concordant);M[k+'n']=int(r.eligible);M[k+'mean']=pp(r.mean_difference);M[k+'p']=pv(r.one_sided_p);M[k+'sites']=int(r.locations_positive)
 M[gs+'genomes']=f'{int(o.loc[(g,"all","marker")].n_genomes):,}'
for sub,ss in [('no_discrepancy','nd'),('arid','arid'),('hyper','hyper')]:
 for con,cs in [('marker','M'),('minus_control','X')]:
  r=c.loc[('full',sub,con,1)];M[ss+cs+'pos']=int(r.positive);M[ss+cs+'n']=int(r.eligible);M[ss+cs+'p']=pv(r.one_sided_p);M[ss+'pairs']=int(r.pairs)
M['twodegp']=pv(c.loc[('full','all','marker',2)].one_sided_p);M['twodegblocks']=int(c.loc[('full','all','marker',2)].blocks)
M['blocks']=int(c.loc[('full','all','marker',1)].blocks);M['pairs']=len(p);M['libraries']=2*len(p)
M['shared']=int((~e.no_detected_match).sum());M['present']=int((t.all_genomes>0).sum());M['families']=len(t)
M['rootdir']=int((t.direction>0).sum());M['subdir']=int((t.direction<0).sum())
u=t[(t.direction>0)&t.full_marker.notna()&(t.cls!='known function')];M['unassignedpos']=int((u.full_marker>0).sum());M['unassignedn']=len(u)
M['rho']=f'{s.spearman_strength_effect:.2f}';M['rhop']=f'{s.spearman_p:.2g}'
M['alhagi']=int((p.Plant_root=='Alhagi sparsifolia').sum());M['artemisia']=int((p.Plant_root=='Artemisia desertorum').sum())
pr=t[(t.priority==True)&(t.direction>0)].set_index('desc')
M['codh']=pp(pr.full_marker.filter(like='CO dehydrogenase').iloc[0]);M['efflux']=pp(pr.full_marker.filter(like='Efflux').iloc[0])
M['codhD']=pp(pr.distinct_label_only_marker.filter(like='CO dehydrogenase').iloc[0]);M['effluxD']=pp(pr.distinct_label_only_marker.filter(like='Efflux').iloc[0])
out=here.parent.parent/'revision';out.mkdir(exist_ok=True)
(out/'external.tex').write_text('\\newcommand{\\Ext}[1]{\\csname Ext@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Ext@{k}\\endcsname{{{v}}}\n' for k,v in M.items()))
names={'full':'All genomes','no_ani95':'Without shared species','no_detected_similarity':'No detected nucleotide similarity','distinct_label_only':'Genera not named in the Rub\' al-Khali','no_similarity_distinct_label':'Both restrictions'}
fn={'all':'All','root_associated':'Root','subsurface_associated':'Subsurface'}
rows=[]
for g in names:
 for fam in fn:
  m=o.loc[(g,fam,'marker')];k=o.loc[(g,fam,'control')];x=o.loc[(g,fam,'minus_control')]
  rows.append(f'{names[g] if fam=="all" else ""} & {fn[fam]} & {int(m.concordant)}/{int(m.eligible)} & {pp(m.mean_difference)} & ${pv(m.one_sided_p)}$ & {int(k.concordant)}/{int(k.eligible)} & {pp(k.mean_difference)} & {int(x.concordant)}/{int(x.eligible)} & {pp(x.mean_difference)} & ${pv(x.one_sided_p)}$ \\\\\n')
(out/'external_rows.tex').write_text(''.join(rows))
print(M)

# ---- comparison among related species
sp=pd.read_table(here/'species_test.tsv').set_index(['genomes','min_locations','families','contrast'])
ss=pd.read_table(here/'species_test_summary.tsv',header=None,index_col=0)[1]
bf=pd.read_table(here/'species_test_by_family.tsv')
N={}
for g,gs in [('full','A'),('no_ani95','B'),('no_detected_similarity','C')]:
 for ml,ms in [(10,''),(5,'five')]:
  for fam,fs in [('all','all'),('root_associated','root'),('subsurface_associated','sub')]:
   for con,cs in [('marker','M'),('control','C'),('minus_control','X')]:
    r=sp.loc[(g,ml,fam,con)];k=gs+ms+fs+cs
    N[k+'pos']=int(r.concordant);N[k+'n']=int(r.testable);N[k+'p']=pv(r.one_sided_p);N[k+'slope']=f'{r.mean_slope:.2f}'
  N[gs+ms+'species']=int(sp.loc[(g,ml,'all','marker')].species)
for k in ['q05','components','largest_component','components_concordant','strata','retained_n','retained_pos','unretained_n','unretained_pos','priority_n','priority_pos','unassigned_n','unassigned_pos']:N[k.replace('_','')]=int(ss[k])
for k in ['map_root','map_bulk','map_min','map_max']:N[k.replace('_','')]=f'{float(ss[k]):.1f}'
u=bf[(bf.cls!='known function')&(bf.n_members_with_function==0)];N['strictunassignedn']=len(u);N['strictunassignedpos']=int((u.signed_slope>0).sum())
N['qroot']=int(((bf.q<.05)&(bf.signed_slope>0)&(bf.direction>0)).sum());N['qsub']=int(((bf.q<.05)&(bf.signed_slope>0)&(bf.direction<0)).sum())
with open(out/'external.tex','a') as h:
 h.write('\\newcommand{\\Sp}[1]{\\csname Sp@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Sp@{k}\\endcsname{{{v}}}\n' for k,v in N.items()))
gn={'full':'All genomes','no_ani95':'Without shared species','no_detected_similarity':'No detected nucleotide similarity'}
rows=[]
for ml in [10,5]:
 for g in gn:
  for fam in fn:
   m=sp.loc[(g,ml,fam,'marker')];k=sp.loc[(g,ml,fam,'control')];x=sp.loc[(g,ml,fam,'minus_control')]
   rows.append(f'{gn[g]+", "+str(int(m.species))+" species" if fam=="all" else ""} & {fn[fam]} & {int(m.concordant)}/{int(m.testable)} & {m.mean_slope:.2f} & ${pv(m.one_sided_p)}$ & {int(k.concordant)}/{int(k.testable)} & {k.mean_slope:.2f} & {int(x.concordant)}/{int(x.testable)} & {x.mean_slope:.2f} & ${pv(x.one_sided_p)}$ \\\\\n')
 if ml==10:rows.append('\\midrule\n')
(out/'species_rows.tex').write_text(''.join(rows))
# Supplementary Data 7: add the species comparison
t=t.merge(bf[['family','carriers','signed_slope','one_sided_p','q']].rename(columns={'carriers':'china_species_carriers','signed_slope':'species_signed_slope','one_sided_p':'species_one_sided_p','q':'species_q'}),on='family',how='left')
t=t.merge(pd.read_table(here/'eq_markers.tsv')[['family','n_members_with_function','batch_retained_RD']],on='family',how='left')
t.to_csv(here/'SupplementaryData7.tsv',sep='\t',index=False)
print(N)

# ---- sensitivity of the species comparison
sv=pd.read_table(here/'species_sensitivity.tsv').set_index(['variant','families','contrast'])
V={}
for v,vs in [('reference_5','reffive'),('genus_names_absent','gen'),('genus_names_absent_5','genfive'),('within_named_genera','within'),('within_named_genera_no_ani95','withinB'),('both_detected_10','both'),('both_detected_5','bothfive'),('share_of_all_reads','total'),('arid','arid'),('hyper_arid','hyper'),('reference','ref'),('r232_reference','rref'),('r232_genus_absent','rgen'),('r232_genus_absent_5','rgenfive'),('r232_within_genera','rwithin'),('r232_within_genera_genus_absent_5','rwithinabs')]:
 for con,cs in [('marker','M'),('control','C'),('minus_control','X'),('all_testable_controls','T')]:
  r=sv.loc[(v,'all',con)];V[vs+cs+'pos']=int(r.concordant);V[vs+cs+'n']=int(r.testable);V[vs+cs+'p']=pv(r.one_sided_p);V[vs+cs+'slope']=f'{r.mean_slope:.2f}';V[vs+cs+'q']=pv(r.permutation_p)
  for fam,fs in [('root_associated','root'),('subsurface_associated','sub')]:
   if (v,fam,con) in sv.index:V[vs+fs+cs+'q']=pv(sv.loc[(v,fam,con)].permutation_p)
 V[vs+'species']=int(sv.loc[(v,'all','marker')].species)
with open(out/'external.tex','a') as h:
 h.write('\\newcommand{\\Sv}[1]{\\csname Sv@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Sv@{k}\\endcsname{{{v}}}\n' for k,v in V.items()))
V['rgenomes']=f"{int(pd.read_table(here/'taxonomy_r232.tsv').classification.str.contains(';g__[^;]').sum()):,}";eqg=set(open(here/'eq_genera_r232.txt').read().split());tg=pd.read_table(here/'taxonomy_r232.tsv').classification.str.extract(r';(g__[^;]+)',expand=False).dropna();V['rabsent']=int((~tg.isin(eqg)).sum());V['rsharedgenera']=len(set(tg)&eqg);V['rgenera']=tg.nunique()
with open(out/'external.tex','a') as h:h.write(''.join(f'\\expandafter\\def\\csname Sv@{k}\\endcsname{{{V[k]}}}\n' for k in ['rgenomes','rabsent','rsharedgenera','rgenera']))
vn={'reference_5':'All genomes, species at five locations','r232_reference':'Common classification (release 232)','r232_within_genera':'Common classification, within genera','r232_genus_absent':'Genera absent from the Rub\' al-Khali, common classification','r232_genus_absent_5':'Same, five locations','r232_within_genera_genus_absent_5':'Same, within genera, five locations','genus_names_absent':'Genus names absent from the Rub\' al-Khali','genus_names_absent_5':'Same, five locations','within_named_genera':'Within named genera','within_named_genera_no_ani95':'Within named genera, without shared species','both_detected_10':'Detected in both samples','both_detected_5':'Same, five locations','share_of_all_reads':'Shares of all reads','arid':'Arid locations','hyper_arid':'Hyper-arid locations'}
rows=[]
for v,fam,lab in [(v,'all',vn[v]) for v in vn][:1]+[('reference_5','root_associated','Same, root-associated families'),('reference_5','subsurface_associated','Same, subsurface-associated families')]+[(v,'all',vn[v]) for v in vn][1:]:
 m=sv.loc[(v,fam,'marker')];k=sv.loc[(v,fam,'control')];x=sv.loc[(v,fam,'minus_control')]
 rows.append(f'{lab} & {int(m.species)} & {int(m.concordant)}/{int(m.testable)} & {m.mean_slope:.2f} & ${pv(m.permutation_p)}$ & {int(k.concordant)}/{int(k.testable)} & {k.mean_slope:.2f} & {int(x.concordant)}/{int(x.testable)} & {x.mean_slope:.2f} & ${pv(x.permutation_p)}$ \\\\\n')
(out/'species_sensitivity_rows.tex').write_text(''.join(rows).replace('& -0.00 &','& 0.00 &'))

# ---- species-level permutation null
pm=pd.read_table(here/'species_permutation.tsv').set_index(['genomes','families','contrast'])
pf=pd.read_table(here/'species_permutation_by_family.tsv')
Z={}
for g,gs in [('full','A'),('no_ani95','B'),('no_detected_similarity','C')]:
 for fam,fs in [('all','all'),('root_associated','root'),('subsurface_associated','sub')]:
  for con,cs in [('marker','M'),('control','C'),('minus_control','X')]:
   Z[gs+fs+cs]=pv(pm.loc[(g,fam,con)].permutation_p)
mk=pf[pf.contrast=='marker'];ck=pf[pf.contrast=='control']
Z['q05']=int((mk.permutation_q<.05).sum());Z['p05']=int((mk.permutation_p<.05).sum());Z['cq05']=int((ck.permutation_q<.05).sum());Z['cp05']=int((ck.permutation_p<.05).sum());Z['cn']=len(ck)
with open(out/'external.tex','a') as h:
 h.write('\\newcommand{\\Pm}[1]{\\csname Pm@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Pm@{k}\\endcsname{{{v}}}\n' for k,v in Z.items()))
# species rows with permutation probabilities for the ten-location block
rows=[]
for g in gn:
 for fam in fn:
  m=sp.loc[(g,10,fam,'marker')];k=sp.loc[(g,10,fam,'control')];x=sp.loc[(g,10,fam,'minus_control')]
  rows.append(f'{gn[g]+", "+str(int(m.species))+" species" if fam=="all" else ""} & {fn[fam]} & {int(m.concordant)}/{int(m.testable)} & {m.mean_slope:.2f} & ${pv(pm.loc[(g,fam,"marker")].permutation_p)}$ & ${pv(m.one_sided_p)}$ & {int(k.concordant)}/{int(k.testable)} & {k.mean_slope:.2f} & {int(x.concordant)}/{int(x.testable)} & {x.mean_slope:.2f} & ${pv(pm.loc[(g,fam,"minus_control")].permutation_p)}$ & ${pv(x.one_sided_p)}$ \\\\\n')
(out/'species_rows.tex').write_text(''.join(rows))
t=t.merge(mk[['family','permutation_p','permutation_q']].rename(columns={'permutation_p':'species_permutation_p','permutation_q':'species_permutation_q'}),on='family',how='left').rename(columns={'species_one_sided_p':'location_sign_p','species_q':'location_sign_q'})
t.to_csv(here/'SupplementaryData7.tsv',sep='\t',index=False)
print(Z)

# ---- functional categories of the families in the species comparison
d=t[t.species_signed_slope.notna()].copy();d['c']=d.cog.fillna('-').str[0]
F={}
for dr,ds in [(-1,'sub'),(1,'root')]:
 g=d[d.direction==dr]
 for c in 'KGCEIPSV':
  F[f'{ds}{c}pos']=int((g[g.c==c].species_signed_slope>0).sum());F[f'{ds}{c}n']=int((g.c==c).sum())
with open(out/'external.tex','a') as h:
 h.write('\\newcommand{\\Fn}[1]{\\csname Fn@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Fn@{k}\\endcsname{{{v}}}\n' for k,v in F.items()))

# ---- rebuilt screen (same-batch comparisons, flagged genomes excluded) in Northwest China
cb=pd.read_table(here/'clean_build_counts.tsv').set_index('contrast');cd_=pd.read_table(here/'clean_build_distinct.tsv').set_index('category').distinct_families
cp=pd.read_table(here/'clean_species_permutation.tsv').set_index(['genomes','families','contrast'])
cf=pd.read_table(here/'clean_families.tsv');cy=pd.read_table(here/'clean_species_permutation_by_family.tsv').query('contrast=="marker"')
orig=set(pd.read_table(here/'families.tsv').family)
K={'rd':int(cb.matched_three_tests['RD']),'rs':int(cb.matched_three_tests['RS']),'ds':int(cb.matched_three_tests['DS']),'distinct':int(cd_['matched_three']),
   'rdshared':int(cf.family.isin(orig).sum()),'rdkept':int(cb.original_three_retained_three['RD']),'rsorig':int(cb.original_three_tests['RS']),'rskept':int(cb.original_three_retained_three['RS']),'dsorig':int(cb.original_three_tests['DS']),'dskept':int(cb.original_three_retained_three['DS']),
   'rdroot':int((cf.direction>0).sum()),'rdsub':int((cf.direction<0).sum())}
for g,gs in [('full','A'),('no_ani95','B'),('no_detected_similarity','C')]:
 for con,cs in [('marker','M'),('control','C'),('minus_control','X')]:
  r=cp.loc[(g,'all',con)];K[gs+cs+'pos']=int(r.concordant);K[gs+cs+'n']=int(r.testable);K[gs+cs+'p']=pv(r.permutation_p);K[gs+cs+'slope']=f'{r.mean_slope:.2f}'
new=cy[~cy.family.isin(orig)];old=cy[cy.family.isin(orig)]
K['newn']=len(new);K['newpos']=int((new.signed_slope>0).sum());K['oldn']=len(old);K['oldpos']=int((old.signed_slope>0).sum())
with open(out/'external.tex','a') as h:
 dg=pd.read_table(here/'clean_diagnosis.tsv',dtype=str).set_index('quantity').value;pw=pd.read_table(here/'clean_power.tsv').set_index('contrast').loc['RD']
 K.update(dgelig=dg['eligible_in_rebuild'],dgsame=dg['same_direction_three_tests'],dgcorr=dg['correlation_first_test'],dgnom=dg['nominal_first_test'],dgtorig=dg['median_abs_first_original'],dgtnew=dg['median_abs_first_rebuilt'],dgbelown=dg['china_below_threshold_same_direction_testable'],dgbelowpos=dg['china_below_threshold_same_direction_agree'],dgkeptn=dg['china_retained_testable'],dgkeptpos=dg['china_retained_agree'],pwlib=int(pw.same_batch_libraries),pwlibo=int(pw.original_libraries),pwgen=f'{int(pw.matched_genomes):,}',pwgeno=f'{int(pw.screen_genomes):,}',pwgenf=f'{int(pw.original_genomes):,}',dgnotn=dg['china_not_retained_testable'],dgnotpos=dg['china_not_retained_agree'],dgrho=f"{float(dg['china_strength_agreement_spearman']):.2f}",dgkan=dg['china_retained_Actinomycetota_testable'],dgkapos=dg['china_retained_Actinomycetota_agree'],dgkpn=dg['china_retained_Pseudomonadota_testable'],dgkppos=dg['china_retained_Pseudomonadota_agree'],dgnan=dg['china_not_retained_Actinomycetota_testable'],dgnapos=dg['china_not_retained_Actinomycetota_agree'],dgnpn=dg['china_not_retained_Pseudomonadota_testable'],dgnppos=dg['china_not_retained_Pseudomonadota_agree'],pwsites=int(pw.same_batch_sites),pwsiteso=int(pw.original_sites))
 h.write('\\newcommand{\\Cl}[1]{\\csname Cl@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Cl@{k}\\endcsname{{{v}}}\n' for k,v in K.items()))
print(K)

# ---- marker gene content of a species as a predictor of its preference
G={};rows=[]
names={'full':'All genomes','no_ani95':'Without shared species','no_detected_similarity':'No nucleotide similarity','within_named_genera':'Within named genera','r232_reference':'Common classification (release 232)','r232_within_genera':'Common classification, within genera'}
for tag,fn in [('o','prediction.tsv'),('r','clean_prediction.tsv')]:
 d=pd.read_table(here/fn).set_index(['genomes','quantity'])
 for g,gs in [('full','A'),('no_ani95','B'),('no_detected_similarity','C'),('within_named_genera','W'),('r232_reference','R'),('r232_within_genera','G')]:
  for qn,qs in [('marker','M'),('matched','C'),('marker_minus_matched','X')]:
   r=d.loc[(g,qn)];G[tag+gs+qs+'r']=f'{r.value:.2f}';G[tag+gs+qs+'p']=pv(r.permutation_p)
  G[tag+gs+'n']=int(d.loc[(g,'marker')].species)
  rows.append(f"{names[g]} & {'317 markers' if tag=='o' else 'Rebuilt screen'} & {G[tag+gs+'n']} & ${G[tag+gs+'Mr']}$ & ${G[tag+gs+'Mp']}$ & ${G[tag+gs+'Cr']}$ & ${G[tag+gs+'Cp']}$ & ${G[tag+gs+'Xp']}$ \\\\\n")
 r=d.loc[('full','upper_minus_lower_third_log10')];G[tag+'third']=f'{r.value:.2f}';G[tag+'fold']=f'{10**r.value:.1f}';G[tag+'thirdp']=pv(r.permutation_p)
 G[tag+'medroot']=int(d.loc[('full','median_root_markers_per_species')].value);G[tag+'medsub']=int(d.loc[('full','median_subsurface_markers_per_species')].value)
 ff=pd.read_table(here/fn.replace('prediction','prediction_families')).set_index('families')
 for k,ks in [('all','all'),('root_associated','root'),('subsurface_associated','sub')]:
  G[tag+'rho'+ks]=f'{ff.spearman[k]:.2f}';G[tag+'rho'+ks+'p']=pv(ff.permutation_p[k]);G[tag+'rho'+ks+'n']=int(ff.testable[k])
(out/'prediction_rows.tex').write_text(''.join(rows))
with open(out/'external.tex','a') as h:
 h.write('\\newcommand{\\Gc}[1]{\\csname Gc@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Gc@{k}\\endcsname{{{v}}}\n' for k,v in G.items()))
print(G)

# ---- scope of the transfer (scope.py, run after the first pass of this script)
if (here/'scope_score.tsv').exists():
 S={}
 sc=pd.read_table(here/'scope_score.tsv').set_index('group');co=pd.read_table(here/'scope_components.tsv').set_index('quantity');ca=pd.read_table(here/'scope_categories.tsv')
 wf=pd.read_table(here/'scope_within_genera_by_family.tsv')
 for g_,k in [("genus shared with the Rub' al-Khali",'shared'),("genus absent from the Rub' al-Khali",'absent'),('no genus assigned','unnamed'),('Actinomycetota','actino'),('Pseudomonadota','pseudo'),('Chloroflexota','chloro'),('Halobacteriota','halo'),('Thermoproteota','thermo')]:
  r=sc.loc[g_];S[k+'n']=int(r.species);S[k+'r']=f'{r.marker_r:.2f}';S[k+'p']=pv(r.marker_p);S[k+'c']=f'{r.matched_r:.2f}';S[k+'x']=pv(r.marker_minus_matched_p)
 for q_,k in [('detection difference (share of locations)','det'),('abundance ratio, both samples, five locations (log10)','abfive'),('abundance ratio, both samples, ten locations (log10)','abten'),('preference (log10, detection in either sample)','pref')]:
  r=co.loc[q_];S[k+'n']=int(r.species);S[k+'r']=f'{r.marker_r:.2f}';S[k+'p']=pv(r.marker_p);S[k+'c']=f'{r.matched_r:.2f}';S[k+'third']=f'{r.upper_minus_lower_third:.2f}';S[k+'thirdp']=pv(r.third_p)
 S['detpoints']=f"{100*co.loc['detection difference (share of locations)'].upper_minus_lower_third:.0f}"
 S['abfivefold']=f"{10**co.loc['abundance ratio, both samples, five locations (log10)'].upper_minus_lower_third:.1f}";S['abtenfold']=f"{10**co.loc['abundance ratio, both samples, ten locations (log10)'].upper_minus_lower_third:.1f}"
 S['detcor']=f"{co.loc['correlation of preference with detection difference'].marker_r:.2f}";S['oneshare']=f"{100*co.loc['median share of informative locations with one sample detected'].marker_r:.0f}"
 m_=wf[wf.contrast=='marker'];c_=wf[wf.contrast=='control']
 S['wgn']=len(m_);S['wgq']=int((m_.permutation_q<.05).sum());S['wgcn']=len(c_);S['wgcq']=int((c_.permutation_q<.05).sum())
 old13=set(pd.read_table(here/'species_permutation_by_family.tsv').query('contrast=="marker" and permutation_q<.05').family);S['wgkept']=int(m_[m_.permutation_q<.05].family.isin(old13).sum());S['wgnew']=S['wgq']-S['wgkept']
 S['catminp']=f'{ca.fisher_p.min():.2f}';S['catn']=len(ca)
 with open(out/'external.tex','a') as h:
  h.write('\\newcommand{\\Sc}[1]{\\csname Sc@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Sc@{k}\\endcsname{{{v}}}\n' for k,v in S.items()))
 rows=[f"{g_} & {int(r.species)} & ${r.marker_r:.2f}$ & ${pv(r.marker_p)}$ & ${r.matched_r:.2f}$ & ${pv(r.marker_minus_matched_p)}$ \\\\\n" for g_,r in sc.iterrows()]
 rows=[r_[0].upper()+r_[1:] for r_ in rows]
 rows+=['\\midrule\n']+[f"{q_[0].upper()+q_[1:]} & {int(r.species)} & ${r.marker_r:.2f}$ & ${pv(r.marker_p)}$ & ${r.matched_r:.2f}$ & \\\\\n" for q_,r in co.iterrows() if r.marker_p==r.marker_p]
 (out/'scope_rows.tex').write_text(''.join(rows))
 (out/'category_rows.tex').write_text(''.join(f"{r.direction.capitalize()} & {r.cog_category} & {r.agree}/{r.families} & ${r.mean_signed_slope:.2f}$ & {r.agree_in_direction}/{r.families_in_direction} & ${r.fisher_p:.2f}$ \\\\\n" for r in ca.itertuples()))
 x=m_[m_.permutation_q<.05].merge(pd.read_table(here/'SupplementaryData7.tsv')[['family','direction','pfam','desc']],on='family');print(x[['direction','pfam','desc','signed_slope','permutation_q']].to_string())
 print(S)

# ---- matched families paired again on prevalence in Northwest China (controls.py)
if (here/'controls.tsv').exists():
 ct=pd.read_table(here/'controls.tsv').set_index(['pairing','families']);T={}
 fp=lambda v:(f'{v:.4f}'.rstrip('0') if v<0.001 else f'{v:.2g}') if v>=1e-4 else '10^{-4}'
 for pn,ps in [('nearest_chinese_carrier_count','n'),('nearest_count_same_main_phylum','p'),('one_to_one_chinese_carrier_count','o'),('one_to_one_same_main_phylum','q')]:
  for fn,fs in [('all','all'),('root_associated','root'),('subsurface_associated','sub')]:
   x=ct.loc[(pn,fn)];T[ps+fs+'n']=int(x.pairs);T[ps+fs+'m']=int(x.marker_concordant);T[ps+fs+'c']=int(x.matched_concordant);T[ps+fs+'q']=fp(x.marker_minus_matched_p)
 with open(out/'external.tex','a') as h:
  h.write('\\newcommand{\\Ct}[1]{\\csname Ct@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Ct@{k}\\endcsname{{{v}}}\n' for k,v in T.items()))

# ---- independent contrasts on trees of the Chinese genomes (phylo.py)
if (here/'phylo.tsv').exists():
 ph=pd.read_table(here/'phylo.tsv').set_index(['analysis','families','contrast']);H={}
 fp=lambda v:f'{v:.4f}'.rstrip('0') if v<0.001 else f'{v:.2g}'
 for fn,fs in [('all',''),('root_associated','root'),('subsurface_associated','sub')]:
  for cn,cs in [('marker','m'),('control','c'),('minus_control','x')]:
   x=ph.loc[('families',fn,cn)];H[fs+cs+'n']=int(x.testable);H[fs+cs+'pos']=int(x.concordant);H[fs+cs+'p']=fp(x.sign_p)
 for cn,cs in [('marker','s'),('matched','sc'),('marker_minus_matched','sx')]:
  x=ph.loc[('genome_score','all',cn)];H[cs+'r']=f'{x.value:.2f}'.replace('-0.00','0.00');H[cs+'p']=fp(x.sign_p);H['sn']=int(x.testable)
 H['lam']=f"{ph.loc[('lambda','all','preference')].value:.2f}"
 pf=pd.read_table(here/'phylo_by_family.tsv');H['q05']=int(((pf.contrast=='marker')&(pf.sign_q<.05)).sum());H['cq05']=int(((pf.contrast=='control')&(pf.sign_q<.05)).sum())
 tree=set(pf[(pf.contrast=='marker')&(pf.sign_q<.05)].family);fam=set(pd.read_table(here/'species_permutation_by_family.tsv').query('contrast=="marker" and permutation_q<.05').family)
 gen=set(pd.read_table(here/'scope_within_genera_by_family.tsv').query('contrast=="marker" and permutation_q<.05').family)
 H['infam']=len(tree&fam);H['inall']=len(tree&fam&gen)
 with open(out/'external.tex','a') as h:
  h.write('\\newcommand{\\Ph}[1]{\\csname Ph@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Ph@{k}\\endcsname{{{v}}}\n' for k,v in H.items()))

# ---- Supplementary Data 7 with the comparisons within genera and on trees; families supported individually (Table 4)
if (here/'phylo_by_family.tsv').exists() and (here/'scope_within_genera_by_family.tsv').exists():
 d7=pd.read_table(here/'SupplementaryData7.tsv');d7=d7[[c for c in d7.columns if not c.startswith(('within_genus_','tree_contrast_','rebuilt_screen_'))]]
 wg=pd.read_table(here/'scope_within_genera_by_family.tsv').query('contrast=="marker"')[['family','signed_slope','permutation_p','permutation_q']].set_axis(['family','within_genus_signed_slope','within_genus_permutation_p','within_genus_permutation_q'],axis=1)
 tr=pd.read_table(here/'phylo_by_family.tsv').query('contrast=="marker"')[['family','signed_slope','sign_p','sign_q']].set_axis(['family','tree_contrast_signed_slope','tree_contrast_sign_p','tree_contrast_sign_q'],axis=1)
 rb=pd.read_table(here/'clean_original.tsv')[['family','three_tests']].set_axis(['family','rebuilt_screen_marker'],axis=1)
 d7=d7.merge(wg,on='family',how='left').merge(tr,on='family',how='left').merge(rb,on='family',how='left')
 d7['rebuilt_screen_marker']=d7.rebuilt_screen_marker.fillna(False).astype(bool)
 d7.to_csv(here/'SupplementaryData7.tsv',sep='\t',index=False)
 qs=['species_permutation_q','within_genus_permutation_q','tree_contrast_sign_q']
 su=d7[(d7[qs]<.05).any(axis=1)].copy();su['k']=(su[qs]<.05).sum(axis=1)
 su=su.sort_values(['direction','k','species_permutation_q'],ascending=[False,False,True])
 fq=lambda v:'--' if v!=v else (f'\\textbf{{{v:.3f}}}' if v<.05 else f'{v:.3f}' if v<.1 else f'{v:.2f}')
 tx=lambda v:str(v).replace('_','\\_').replace(',',', ')
 (out/'supported_rows.tex').write_text(''.join(f"{tx(r.family.split('::')[1])} & {tx(r.pfam) if r.pfam==r.pfam else 'no Pfam domain'} & {'Root' if r.direction>0 else 'Subsurface'} & {int(r.china_species_carriers)} & {fq(r.species_permutation_q)} & {fq(r.within_genus_permutation_q)} & {fq(r.tree_contrast_sign_q)} & {'yes' if r.rebuilt_screen_marker else ''} \\\\\n" for r in su.itertuples()))
 U={'n':len(su),'all':int((su.k==3).sum()),'root':int((su.direction>0).sum()),'sub':int((su.direction<0).sum()),'rebuilt':int(su.rebuilt_screen_marker.sum()),'allrebuilt':int(su[su.k==3].rebuilt_screen_marker.sum())}
 z=pd.read_table(here/'presence.tsv.gz',header=None);a_=set(z[z[1].str.endswith('F14PRr2_497739_47')][0]);b_=set(z[z[1].str.endswith('F2Sr2_226183_8')][0])
 U['sbp']=len(a_);U['sbpboth']=len(a_&b_);U['perm']=len(b_)
 pr=d7[(d7.priority==True)&d7.species_signed_slope.notna()];U['prin']=len(pr);U['pripos']=int((pr.species_signed_slope>0).sum())
 with open(out/'external.tex','a') as h:
  h.write('\\newcommand{\\Su}[1]{\\csname Su@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Su@{k}\\endcsname{{{v}}}\n' for k,v in U.items()))
 print(U);print(su[['family','pfam','direction','china_species_carriers']+qs+['rebuilt_screen_marker']].to_string())
