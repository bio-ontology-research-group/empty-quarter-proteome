#!/usr/bin/env python3
"""Generate every supplementary numeric table from package results."""
import sys,re
from pathlib import Path
import pandas as pd,numpy as np
R=Path(sys.argv[1]);O=R/'generated'
def read(p):return pd.read_csv(R/p,sep='\t')
def number(x):return f'{float(x):,g}'
def write(name,rows): (O/(name+'_rows.tex')).write_text('\n'.join(' & '.join(map(str,row))+r' \\' for row in rows)+'\n')
rows=[]
for _,r in read('nulls/habitat_null_summary.tsv').sort_values('lam',ascending=False).iterrows():
 rows.append(['Habitat',number(r.lam),number(r.screen_median),number(r.tree_median),f'{number(r.both_median)} ({number(r.both_max)})'])
for _,r in read('nulls/gene_null_summary.tsv').sort_values('h2',ascending=False).iterrows():
 def med(x):return number(float(x.split()[0]))
 rows.append(['Gene families',number(r.h2),med(r.matched_screen_total),med(r.matched_tree_total),f'{med(r.matched_both_total)} ({r.matched_both_total.split("-")[-1].rstrip(")")})'])
write('null',rows)
B=read('rp_benchmark/sim_summary_by_setting.tsv');rows=[]
for (n,lam),g in B.groupby(['nplant','lam'],sort=True):
 row=[number(n),number(lam)]
 for rule in ['both','rp','rp_both']:
  # Producer names are validated; no fallback to another estimand.
  r=g[g.rule==rule].iloc[0];row += [number(r.returned),'--' if n==0 else f'{100*r.purity:.0f}','--' if n==0 else f'{100*r.recovery:.0f}']
 rows.append((n,lam,row))
write('benchmark',[r for _,_,r in sorted(rows,key=lambda x:(x[0],-x[1]))])
A=read('generated/sensitivity_counts.tsv');rows=[]
settings=[('renorm','Renormalised abundances'),('clr','Centred log-ratios'),('clrdet','Centred log-ratios (detected-species reference)'),('refined',r'Mapping at a minimum identity of 95\%'),('root_only','Root-adjacent libraries'),('visit_balanced','Visits weighted equally within sites'),('root_visit_balanced','Root-adjacent libraries, visits weighted equally'),('campaign','One campaign omitted'),('within_batch','Matched batch for compartments; largest batch for transect'),('known_batch','Batch restriction with recorded extraction kit'),('pass','Passing the chimerism screen'),('pass90',r'Passing and at least 90\% complete')]
for key,label in settings:
 row=[label]
 for group in ['compartment','transect']:
  if group=='compartment' and key in ('root_only','visit_balanced','root_visit_balanced'):
   row += ['--']
  elif key=='campaign':
   x=A[(A.setting.str.startswith('leave_campaign_'))&(A.group==group)]
   def ran(c):return f'{x[c].min()}--{x[c].max()}'
   row += [ran('markers')+' ('+ran('stable')+')']
  else:
   x=A[(A.setting==key)&(A.group==group)].iloc[0];c,s=('three','three_stable') if key in ['pass','pass90'] else ('markers','stable')
   row += [f'{x[c]} ({x[s]})']
 rows.append(row)
write('sensitivity',rows)
C=read('habitat_marker_candidates.tsv.gz');C=C[(C.rp_q<.05)&(np.sign(C.rp_t)==np.sign(C.screen_t))&(C.site_support>=.9)]
rows=[]
for block in [3,6,10]:
 if block==6:nums={k:int(((C.variable==k)&(C.block_support>=.9)).sum()) for k in ['RS','RD','DS','km']}
 else:
  x=read(f'sensitivity/revision_block{block}_by_marker.tsv.gz')
  # Support tables contain a row per primary family and habitat variable.
  x=C[['family','variable']].merge(x,on=['family','variable'],validate='one_to_one')
  nums={k:int(((x.variable==k)&(x[f'support_block{block}']>=.9)).sum()) for k in ['RS','RD','DS','km']}
 rows.append([block]+[f'{nums[k]} of {int((C.variable==k).sum())}' for k in ['RS','RD','DS','km']])
write('spatial',rows)
P=read('neighbour_precision_by_category.tsv');H=read('neighbour_heldout_precision_by_category.tsv');H=H[H.scheme=='lineage_and_family']
labels=[('N','Motility'),('C','Energy production'),('G','Carbohydrates'),('Q','Secondary metabolites'),('P','Ion transport'),('E','Amino acids'),('J','Translation'),('T','Signal transduction'),('M','Cell wall and membrane'),('H','Coenzymes'),('L','Replication and repair'),('U','Secretion'),('I','Lipids'),('D','Cell division'),('O','Turnover, chaperones'),('F','Nucleotides'),('V','Defence'),('K','Transcription')];rows=[]
for cat,label in labels:
 row=[f'{label} ({cat})']
 for rule in ['permissive','strict']:
  r=P[(P.rule==rule)&(P.category==cat)].iloc[0];h=H[(H.rule==rule)&(H.category==cat)].iloc[0]
  row += [number(r.true_n),f'{100*r.recall:.0f}',number(r.predicted_n),f'{100*r.precision:.0f}',f'{100*h.precision:.0f}',number(r.calls_unassigned)]
 rows.append(row)
write('neighbour',rows)
S=read('repair/soil_sites.tsv');trait='KEGG repair: all classes';adj='adjusted|'+trait
rows=[]
names={"Rub' al-Khali (this study)":("Rub' al-Khali",'this study'),'JGI_soil_arid 33.3,-116.3':('Anza-Borrego, California','SPIRE'),'Negev biocrust (Avdat)':('Negev, soil crust','PRJEB36534'),'Tengger Desert':('Tengger','PRJEB60065'),'North Australian Desert':('Northern Australia','survey'),'Sonoran Desert':('Sonora','survey')}
desert=S[S.kind=='desert'].sort_values(adj,ascending=False)
desert=pd.concat([desert[desert.site.str.startswith("Rub'")],desert[~desert.site.str.startswith("Rub'")]])
for _,r in desert.iterrows():
 label,source=names.get(r.site,(r.site.replace(' Desert',''),'survey'))
 rows.append([label,source,number(r.n_genomes),f'{r[trait]:.1f}',f'${r[adj]:+.1f}$'])
for kind,label,source in [('other soil','Other soil','SPIRE'),('cold soil','Cold and polar soil','SPIRE'),('polar desert','Polar desert','survey')]:
 g=S[S.kind==kind]
 rows.append([f'{label}, {len(g)} sites',source,number(g.n_genomes.sum()),f'{g[trait].mean():.1f} ({g[trait].min():.1f} to {g[trait].max():.1f})',f'${g[adj].mean():+.1f}$ (${g[adj].min():+.1f}$ to ${g[adj].max():+.1f}$)'])
write('repair',rows)
C=read('missed_homologue_calibration.tsv');V={'bacteria':read('missed_homologue_validation.tsv'),'thermoplasmatota':read('missed_homologue_validation_thermoplasmatota.tsv')};cols=[(s,t) for s in V for t in [70,150]];rows=[]
for b in range(1,11):
 row=[b]
 for s,t in cols:
  r=C[(C['set']==s)&(C.T2==t)&(C['bin']==b)].iloc[0];row += [f'{100*r.predicted:.1f}',f'{100*r.observed:.1f}']
 rows.append(row)
rows.append(['All genes']+[f'{100*V[s].set_index("T2").loc[t,c]:.1f}' for s,t in cols for c in ['predicted_share','observed_share']])
rows.append(['AUC']+[r'\multicolumn{2}{c}{'+f'{V[s].set_index("T2").loc[t,"auc"]:.2f}'+'}' for s,t in cols])
ece=[]
for s,t in cols:
 g=C[(C['set']==s)&(C.T2==t)];ece.append(float((abs(g.observed-g.predicted)*g.genes).sum()/g.genes.sum()))
rows.append(['ECE']+[r'\multicolumn{2}{c}{'+f'{100*v:.1f}'+'}' for v in ece]);write('calibration',rows)
# The public locus tags identify each example without internal assembly aliases.
s='\n'.join((R/'loci_examples_table.tex').read_text().splitlines()[3:])+'\n';s=re.sub(r'; genome .*?\}\}',r'}}',s)
s=s.replace('Family without known domain','Alcohol-dehydrogenase neighbour')
(O/'loci_rows.tex').write_text(s)
def mnum(val): return re.sub(r'(?<![A-Za-z0-9])-(?=\d)', r'\\ensuremath{-}', str(val))
def fmt_p(val):
 v=float(val)
 if v<1e-3:
  exp=int(np.floor(np.log10(v))); man=v/(10**exp)
  return f'${man:.1f}\\times 10^{{{exp}}}$'
 return f'{v:.3f}' if v<0.1 else f'{v:.2f}'
# Supplementary Table: measured environmental axes and whole-proteome traits
if (R/'environment').exists():
 em=read('environment/module_effects_annotated.tsv'); ej=read('environment/joined_exposure.tsv')
 cons36=set(em.loc[em.axis.eq('pH')&em.conservative_block_subset,'family'])
 ax_rows=[]
 for ax,label in [('pH','Soil pH'),('field_temperature_C',r'Field temperature ($^\circ$C)'),('mean_air_temperature_C',r'Mean air temperature ($^\circ$C)'),('mean_relative_humidity_pct',r'Mean relative humidity (\%)')]:
  g=em[em.axis==ax]; ok=ej[ax].notna(); ns,nsi=int(ok.sum()),int(ej.loc[ok,'site'].nunique())
  resid=100*float(g.residual_exposure_fraction.iloc[0]); ident=g.status.iloc[0]!='not identifiable'
  c_raw=read(f'environment/{ax}_raw/combined_calls.tsv'); c_res=read(f'environment/{ax}_residual_geography/combined_calls.tsv')
  t_raw,t_raw36=int(c_raw.three_test.sum()),int(c_raw.loc[c_raw.three_test,'family'].isin(cons36).sum())
  t_res,t_res36=int(c_res.three_test.sum()),int(c_res.loc[c_res.three_test,'family'].isin(cons36).sum())
  sl_sig=str(int(((g.ci_low>0)|(g.ci_high<0)).sum())) if ident else '--'
  mse_sig=str(int((g.block_improvement_ci_low>0).sum()))
  ax_rows.append([label,f'{ns} ({nsi})',f'{resid:.1f}','Identifiable' if ident else 'Collinear',f'{t_raw} ({t_raw36})',f'{t_res} ({t_res36})',sl_sig,mse_sig])
 write('environment_axes',ax_rows)
 ea=read('environment/acidic_and_OGT_traits.tsv')
 trait_labels={'frac_pi_lt5':r'Proteome $\mathrm{pI}<5$ fraction','acidic_excess':'Acidic residue excess','pi_median':r'Median protein $\mathrm{pI}$','predicted_ogt_c':r'Predicted OGT ($^\circ$C)'}
 axis_labels=[('pH_raw','Soil pH (raw)'),('pH_residual_geography','Soil pH (residual)'),('field_temperature_C_raw','Field temperature (raw)'),('field_temperature_C_residual_geography','Field temperature (residual)'),('mean_air_temperature_C_raw','Mean air temperature (raw)'),('mean_relative_humidity_pct_raw','Mean relative humidity (raw)')]
 tr_rows=[]
 for ax,alabel in axis_labels:
  for out,olabel in trait_labels.items():
   r=ea[(ea.axis==ax)&(ea.outcome==out)].iloc[0]
   span=abs(float(r.ci_high)-float(r.ci_low))
   prec=5 if span<0.001 else (4 if span<0.01 else (3 if span<0.1 else 2))
   if float(r.ci_low)<0 and round(float(r.ci_low),prec)==0: prec=min(5,prec+1)
   def fnum(x):
    s=f'{float(x):.{prec}f}'
    return s[1:] if s.startswith('-') and float(s)==0.0 else s
   tr_rows.append([alabel,olabel,f'{int(r.n_genomes):,}',mnum(f'{fnum(r.slope)} ({fnum(r.ci_low)} to {fnum(r.ci_high)})'),fmt_p(r.q)])
 write('environment_traits',tr_rows)
# Supplementary Table: Fitness Browser categorical agreement and condition-specific ablation
if (R/'fitness_ablation').exists():
 FA=read('shortlist/fitness_agreement.tsv').set_index('rule')
 write('fitness_categorical',[[rule.capitalize(),f"{int(FA.at[rule,'compared']):,}",f"{100*FA.at[rule,'agreement']:.1f}\\% ({100*FA.at[rule,'ci_low']:.1f} to {100*FA.at[rule,'ci_high']:.1f}\\%)",f"{100*FA.at[rule,'expected']:.1f}\\%",f"{FA.at[rule,'odds_ratio']:.2f}",fmt_p(FA.at[rule,'fisher_p'])] for rule in ['permissive','strict']])
 FG=read('fitness_ablation/gate.tsv').set_index('condition_class'); FS=read('fitness_ablation/summary.tsv'); FH=read('fitness_ablation/heldout.tsv')
 cl_labels={'carbon_utilisation':'Carbon utilisation','ionic_osmotic':'Ionic or osmotic stress','iron_limitation':'Iron limitation','motility':'Motility'}
 ab_rows=[]
 for cl in ['carbon_utilisation','ionic_osmotic','iron_limitation','motility']:
  g=FG.loc[cl]
  for sens,slbl in [('all','all'),('exclude_literature','excl. lit.')]:
   r=FS[(FS.condition_class==cl)&(FS.sensitivity==sens)].iloc[0]
   ntest=int(FH[(FH.condition_class==cl)&(FH.sensitivity==sens)].n_test.sum())
   tested_cell=f"{ntest:,} ({int(g.positive):,})" if sens=='all' else f"{ntest:,}"
   ab_rows.append([f"{cl_labels[cl]} ({slbl})",f"{int(g.independent_groups):,}" if sens=='all' else '--',f"{int(r.species)}",tested_cell,mnum(f"{r.brier_improvement:.6f} ({r.ci_low:.6f} to {r.ci_high:.6f})"),mnum(f"{r.precision20_improvement:.4f} ({r.precision_ci_low:.4f} to {r.precision_ci_high:.4f})")])
 write('fitness_ablation',ab_rows)
# Supplementary Table: 90-case conditional phylogenetic grouping benchmark
if (R/'companion_benchmark').exists():
 ca=read('companion_benchmark/conditional_all.tsv'); cs=read('companion_benchmark/conditional_summary.tsv')
 cb_rows=[]
 for _,r in cs.sort_values(['nplant','phylogenetic_share'],ascending=[True,False]).iterrows():
  g=ca[(ca.nplant==r.nplant)&(ca['lambda']==r.phylogenetic_share)]
  bp=g.groupby('seed').baseline_precision.mean().dropna().mean(); rp=g.groupby('seed').retained_precision.mean().dropna().mean(); rr=g.groupby('seed').retained_recall.mean().dropna().mean()
  gain=mnum(f'{100*r.precision_gain:.2f} ({100*r.ci_low:.2f} to {100*r.ci_high:.2f})') if pd.notna(r.ci_low) else mnum(f'{100*r.precision_gain:.2f} (n=1)')
  cb_rows.append([int(r.nplant),number(r.phylogenetic_share),int(r.replicates),f'{100*bp:.1f}',f'{100*rp:.1f}',gain,f'{100*rr:.1f}','Pass' if bool(r.gate_pass) else 'Below gate'])
 write('cond_benchmark',cb_rows)
# Supplementary Table: Qaidam Basin recovery-source test
if (R/'external_deserts').exists():
 qa=read('external_deserts/qaidam_associations.tsv')
 q_rows=[]
 for mode,mlbl in [('original_50pct_80cov',r'50\% identity, 80\% coverage'),('remote_30pct_50cov',r'30\% identity, 50\% coverage')]:
  gm=qa[(qa['mode']==mode)&qa.marker&qa.tested]; gc=qa[(qa['mode']==mode)&(~qa.marker)&qa.tested]
  ge=gm[gm.original_direction==1]
  q_rows.append([mlbl,f'{len(gm):,}',int((gm.q<.05).sum()),f'{gm.q.min():.3f}',f'{len(gc):,}',int((gc.q<.05).sum()),f'{int(ge.concordant.sum())}/{len(ge)} ({100*ge.concordant.mean():.1f}\\%)'])
 write('qaidam',q_rows)
 qe_rows=[]
 for flbl,fid in [('DUF4212','V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33'),('DUF7990','V57PRr2__self_SemiBin_108::V57PRr2_115942_2'),('ADH neighbour','48PRr1__SemiBin_201::48PRr1_1365832_18')]:
  for mode,mlbl in [('original_50pct_80cov',r'50\%/80\%'),('remote_30pct_50cov',r'30\%/50\%')]:
   r=qa[(qa['mode']==mode)&(qa.family==fid)].iloc[0]
   qe_rows.append([flbl,mlbl,int(r.carriers),mnum(f'{r.log_reported_EC_difference:.2f} ({r.ci_low:.2f} to {r.ci_high:.2f})'),f'{r.q:.2f}'])
 write('qaidam_examples',qe_rows)
print('Generated all supplementary table bodies')
