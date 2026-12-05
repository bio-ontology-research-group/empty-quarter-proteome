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
settings=[('renorm','Renormalised abundances'),('clr','Centred log-ratios'),('clrdet','Centred log-ratios, paired detections'),('refined',r'Mapping at a minimum identity of 95\%'),('root_only','Root-adjacent libraries'),('visit_balanced','Visits weighted equally within sites'),('root_visit_balanced','Root-adjacent libraries, visits weighted equally'),('campaign','One campaign omitted'),('within_batch','Matched batch for compartments; largest batch for transect'),('known_batch','Batch restriction with recorded extraction kit'),('pass','Passing the chimerism screen'),('pass90',r'Passing and at least 90\% complete')]
for key,label in settings:
 row=[label]
 for group in ['compartment','transect']:
  if key=='campaign':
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
  r=C[(C['set']==s)&(C.T2==t)&(C['bin']==b)].iloc[0];row += [f'{100*r.predicted:.2f}' if s=='bacteria' and t==150 and b==6 else f'{100*r.predicted:.1f}',f'{100*r.observed:.1f}']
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
s=s.replace(r'\multicolumn{5}{l}',r'\multicolumn{5}{p{15.6cm}}')
(O/'loci_rows.tex').write_text(s)
print('Generated all supplementary table bodies')
