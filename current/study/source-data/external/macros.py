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
for v,vs in [('reference_5','reffive'),('genus_names_absent','gen'),('genus_names_absent_5','genfive'),('within_named_genera','within'),('within_named_genera_no_ani95','withinB'),('both_detected_10','both'),('both_detected_5','bothfive'),('share_of_all_reads','total'),('arid','arid'),('hyper_arid','hyper'),('reference','ref')]:
 for con,cs in [('marker','M'),('control','C'),('minus_control','X'),('all_testable_controls','T')]:
  r=sv.loc[(v,'all',con)];V[vs+cs+'pos']=int(r.concordant);V[vs+cs+'n']=int(r.testable);V[vs+cs+'p']=pv(r.one_sided_p);V[vs+cs+'slope']=f'{r.mean_slope:.2f}';V[vs+cs+'q']=pv(r.permutation_p)
  for fam,fs in [('root_associated','root'),('subsurface_associated','sub')]:
   if (v,fam,con) in sv.index:V[vs+fs+cs+'q']=pv(sv.loc[(v,fam,con)].permutation_p)
 V[vs+'species']=int(sv.loc[(v,'all','marker')].species)
with open(out/'external.tex','a') as h:
 h.write('\\newcommand{\\Sv}[1]{\\csname Sv@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Sv@{k}\\endcsname{{{v}}}\n' for k,v in V.items()))
vn={'genus_names_absent':'Genus names absent from the Rub\' al-Khali','genus_names_absent_5':'Same, five locations','within_named_genera':'Within named genera','within_named_genera_no_ani95':'Within named genera, without shared species','both_detected_10':'Detected in both samples','both_detected_5':'Same, five locations','share_of_all_reads':'Shares of all reads','arid':'Arid locations','hyper_arid':'Hyper-arid locations'}
rows=[]
for v in vn:
 m=sv.loc[(v,'all','marker')];k=sv.loc[(v,'all','control')];x=sv.loc[(v,'all','minus_control')]
 rows.append(f'{vn[v]} & {int(m.species)} & {int(m.concordant)}/{int(m.testable)} & {m.mean_slope:.2f} & ${pv(m.permutation_p)}$ & {int(k.concordant)}/{int(k.testable)} & {k.mean_slope:.2f} & {int(x.concordant)}/{int(x.testable)} & {x.mean_slope:.2f} & ${pv(x.permutation_p)}$ \\\\\n')
(out/'species_sensitivity_rows.tex').write_text(''.join(rows))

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
 h.write('\\newcommand{\\Cl}[1]{\\csname Cl@#1\\endcsname}\n'+''.join(f'\\expandafter\\def\\csname Cl@{k}\\endcsname{{{v}}}\n' for k,v in K.items()))
print(K)
