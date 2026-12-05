"""Generate typeset table bodies and a numeric receipt from result tables. Run under Slurm."""
import sys,json,re
from pathlib import Path
import pandas as pd,numpy as np
from publication_helpers import domain_names
R=Path(sys.argv[1]);O=R/'generated';O.mkdir(exist_ok=True)
def esc(s): return str(s).replace('_',r'\_').replace('&',r'\&').replace('%',r'\%')
def math_numbers(value):
 return re.sub(r'(?<![A-Za-z0-9])-(?=\d)', r'\\ensuremath{-}', str(value))
def domain_label(value):
 return esc(domain_names(value)).replace('none (E<=1e-3)',r'unassigned ($E \le 10^{-3}$)')
def write(name,rows): (O/name).write_text('\n'.join('{' + str(r[0]) + '} & ' + ' & '.join(map(str,r[1:]))+r' \\' for r in rows)+'\n')
J=json.loads((R/'revision_counts.json').read_text());I=pd.read_csv(R/'site_resample_intervals.tsv',sep='\t');print('INTERVALS',I.to_string(index=False))
species_labels={'RS':'root-adjacent vs surface','RD':'root-adjacent vs subsurface','DS':'subsurface vs surface','km':'position along transect'}
species_counts={label:int(n) for label,n in re.findall(r'^== (.+): species (\d+),', (R/'tests/screen.log').read_text(), re.M)}
if set(species_counts) != set(species_labels.values()):
 raise ValueError('Primary screen log lacks the complete phenotype cohort counts')
rows=[]
for k,label in [('RS','Root-adjacent vs surface'),('RD','Root-adjacent vs shallow subsurface'),('DS','Shallow subsurface vs surface'),('km','Position along transect'),('any','At least one variable')]:
 z=I[(I.resampling=='sites')&(I.variable==k)&(I.rule=='both')].iloc[0]
 species=species_counts[species_labels[k]] if k in species_labels else None
 vals=[label,f'{species:,}' if species else '',f"{J['tested'][k]:,}",f"{J['screen'][k]:,}",f"{J['tree'][k]:,}",f"{J['two']['families' if k=='any' else k]:,} ({int(z.lo_2_5):,}--{int(z.hi_97_5):,})",J['three']['families' if k=='any' else k],J['stable']['families' if k=='any' else k]]
 rows.append(vals)
write('primary_rows.tex',rows)
T=pd.read_csv(R/'marker_biology/marker_taxa_family.tsv',sep='\t').head(10)
write('taxa_rows.tex',[[esc(r.lineage.split(';')[-1][3:]),r.lineage.split(';')[0][3:],r.species_genomes,r.markers_main_carrier,r['RS+']+r['RD+'],r['RS-']+r['RD-'],r['km+'],r['km-']] for _,r in T.iterrows()])
G=pd.read_csv(R/'marker_biology/marker_function_groups.tsv',sep='\t').fillna('');write('function_rows.tex',[[esc(r['function']),*[r[k] for k in ['root-adjacent','away from roots','east','west','subsurface','surface']]] for _,r in G.iloc[1:].iterrows()])
S=pd.read_csv(R/'shortlist/shortlist_stable_three_test.tsv',sep='\t');L=pd.read_csv(R/'shortlist/shortlist_unassigned_literature.tsv',sep='\t');print('LITERATURE',L.columns.tolist());print(L.head(1).to_string(index=False))
U=S[S['class']=='match, no function'];print('SHORTLIST',len(U),U.family.nunique(),S.cooc_group.nunique());print(U.columns.tolist())
# Domain labels are the audited representative annotations. Group identifiers stay in the machine-readable table.
D=L.set_index('family');rows=[]
for _,r in U.iterrows():
 lit=D.loc[r.family];cat=str(lit.lit_class)
 rows.append([{'RS':'R/S','RD':'R/D','DS':'D/S','km':'Transect'}[r.variable]+' ('+({'RS':{'+' :'R','-':'S'},'RD':{'+':'R','-':'D'},'DS':{'+':'D','-':'S'},'km':{'+':'east','-':'west'}}[r.variable][r.direction])+')',*[math_numbers(f'{r[k]:.1f}') for k in ['screen_t','tree_t','rp_t']],f'{100*r.site_support:.0f}'+r'\%',f'{r.species:,} ({r.phyla})',domain_label(lit.pfam_tigrfam_2026)+' ('+cat+')'])
write('shortlist_rows.tex',rows)
E=pd.read_csv(R/'effects/function_effects.tsv',sep='\t');rows=[]
for _,r in E.iterrows():
 if r.variable=='km':val=f'{r.median_difference:.0f} ({r.ci_low:.0f} to {r.ci_high:.0f})';unit='km'
 else:val=f'{10**r.median_difference:.2f} ({10**r.ci_low:.2f} to {10**r.ci_high:.2f})';unit='fold'
 rows.append([esc(r['function']),{'RS':'R/S','RD':'R/D','DS':'D/S','km':'Transect'}[r.variable],'$'+r.direction+'$',r.taxonomic_families,math_numbers(val)+' '+unit])
write('effect_rows.tex',rows)
print('TOP_TAXA',T.markers_main_carrier.sum());print('GENERA',pd.read_csv(R/'marker_biology/marker_taxa_genus.tsv',sep='\t').head(5).to_string(index=False))
C=pd.read_csv(R/'habitat_marker_candidates.tsv.gz',sep='\t');C=C[(C.rp_q<.05)&(np.sign(C.rp_t)==np.sign(C.screen_t))]
for label,f in [('DUF4212','V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33'),('DUF7990','V57PRr2__self_SemiBin_108::V57PRr2_115942_2'),('ADH','48PRr1__SemiBin_201::48PRr1_1365832_18')]:
 print(label,'MARKER',C[C.family==f].to_string(index=False));print(label,'EFFECT',pd.read_csv(R/'effects/marker_effects.tsv',sep='\t').query('family==@f').to_string(index=False))
# The current soil cohort is compared with the explicitly identified full-catalogue calibration experiments.
H=pd.read_csv(R/'habitat_tests_by_family.tsv.gz',sep='\t').set_index('family')
for k in ['RS','RD','DS','km']:
 print('BLOCK6',k,sum((C.variable==k)&(C.site_support>=.9)&(C.block_support>=.9)))
if (R/'sensitivity/revision_membership.tsv.gz').exists():
 A=pd.read_csv(R/'sensitivity/revision_membership.tsv.gz',sep='\t');out=[]
 for name,a in A.groupby('setting'):
  for group,ks in [('compartment',['RS','RD','DS']),('transect',['km']),('root',['RS','RD'])]:
   x=a[a.variable.isin(ks)];out.append(dict(setting=name,group=group,markers=x[x.returned_two].family.nunique(),stable=x[x.returned_two&x.stable].family.nunique(),three=x[x.returned_three].family.nunique(),three_stable=x[x.returned_three&x.stable].family.nunique(),baseline=x[x.cohort_baseline].family.nunique(),matched=x[x.cohort_baseline&x.returned_two].family.nunique()))
 pd.DataFrame(out).to_csv(O/'sensitivity_counts.tsv',sep='\t',index=False)
# Expected values are regenerated only after analysis. The old/new receipt is retained for review.
import checks
v=checks.recompute(str(R));(O/'checked_numbers.json').write_text(json.dumps(v,indent=2)+'\n')
