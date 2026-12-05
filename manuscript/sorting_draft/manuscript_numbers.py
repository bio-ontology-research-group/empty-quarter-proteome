#!/usr/bin/env python3
"""Generate manuscript numbers from checked analysis outputs and companion receipts."""
import sys,json,re
from pathlib import Path
import pandas as pd
import checks
R=Path(sys.argv[1]); values=checks.recompute(str(R))
values.update(json.loads((R/'second_pass/numbers.json').read_text()))
values.update(json.loads((R/'allele_numbers.json').read_text()))
for _,r in pd.read_csv(R/'effects/function_effects.tsv',sep='\t').iterrows():
 if r.variable=='km' and r.direction=='+' and r['function'] in ['Sodium:proton exchangers','BCCT transporters of compatible solutes']:
  label='sodium' if r['function']=='Sodium:proton exchangers' else 'solute'
  for col in ['median_difference','ci_low','ci_high']: values[label+'_'+col]=round(r[col])
for label,f in [('duf4212','V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33'),('duf7990','V57PRr2__self_SemiBin_108::V57PRr2_115942_2'),('adh','48PRr1__SemiBin_201::48PRr1_1365832_18')]:
 e=pd.read_csv(R/'effects/marker_effects.tsv',sep='\t');r=e[(e.family==f)&(e.variable=='km')].iloc[0]
 for col in ['median_difference','ci_low','ci_high']:values[label+'_'+col]=round(r[col])
 values[label+'_strata']=int(r.taxonomic_families)
 if label=='adh':
  values['adh_west']=round(-r.median_difference);values['adh_west_low']=round(-r.ci_high);values['adh_west_high']=round(-r.ci_low)
# Companion evidence is frozen from the cited manuscripts; its source and commit are recorded beside it.
values.update(json.loads((R/'second_pass/companion_numbers.json').read_text())['values'])
def fmt(value):
 if isinstance(value,int):return f'{value:,}'
 return str(value)
lines=[r'\newcommand{\Result}[1]{\ifcsname Result@#1\endcsname\csname Result@#1\endcsname\else\errmessage{Unknown numerical claim: #1}\fi}']
for key,value in sorted(values.items()):
 lines.append(r'\expandafter\def\csname Result@'+key+r'\endcsname{'+fmt(value)+'}')
# Short aliases used at the review's changed passages.
for name,key in {'TransectBatchLibraries':'transect_batch_libraries','TransectBatchSites':'transect_batch_sites','ViromeDefenceSlope':'virome_defence_slope','ViromeDefenceLow':'virome_defence_low','ViromeDefenceHigh':'virome_defence_high','PhotolyaseDifference':'photolyase_difference'}.items():
 lines.append('\\newcommand{\\'+name+'}{\\Result{'+key+'}}')
(R/'generated/manuscript_numbers.tex').write_text('\n'.join(lines)+'\n')
(R/'generated/manuscript_numbers.json').write_text(json.dumps(values,indent=2)+'\n')
print('Generated',len(values),'checked manuscript values')
