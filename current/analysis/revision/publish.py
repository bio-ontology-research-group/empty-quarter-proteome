"""Generate revised table bodies and revision-specific manuscript numbers."""
from pathlib import Path
import pandas as pd,numpy as np
import os,json
os.chdir(Path(__file__).resolve().parents[1])
def table(path,rows):
 Path('revision/'+path+'.tex').write_text(''.join(' & '.join(map(str,row))+r' \\'+'\n' for row in rows))
def get(n):return pd.read_csv('revision/'+n+'.tsv',sep='\t')
def env(n):return get('environment/results/'+n)
def ci(r):return f'{r.slope:.3g} ({r.ci_low:.3g} to {r.ci_high:.3g})'
table('fitness/rows',[[dict(carbon_utilisation='Carbon use',ionic_osmotic='Ionic stress',iron_limitation='Iron limitation',motility='Motility')[r.condition],r.organisms,r.n,*[f'{x:.5f}' for x in (r.prevalence,r.baseline,r.habitat)],f'{r.gain:.5f} ({r.low:.5f} to {r.high:.5f})'] for r in get('fitness/summary').query("subset=='release'").itertuples()])
a=env('environment_family_spatial_summary').query("model=='spline'").set_index('axis')
b=env('environment_phylogenetic_summary').query("model=='spline_residual'").set_index('axis')
axis={'mean_air_temperature_C':'Air temperature','mean_relative_humidity_pct':'Humidity','pH':'Soil pH','field_temperature_C':'Field temperature'}
table('axes',[[label,f'{a.loc[k,"tested"]:,}',f'{a.loc[k,"min_q_screened"]:.3f}',a.loc[k,'screened_families_q_lt_05'],b.loc[k,'both_same_direction_screen_universe']] for k,label in axis.items() if k in a.index])
trait={'frac_pi_lt5':'Fraction below pI 5','pi_median':'Median pI','acidic_excess':'Acidic excess','predicted_ogt_c':'Predicted optimum'}
flips=env('environment_genome_traits_spatial_check').set_index(['axis','outcome'])
table('traits',[[axis[r.axis]+(' (raw)' if r.model=='raw' else ' (residual)'),trait[r.outcome],r.n_genomes,ci(r),f'{r.q:.2g}','--' if r.model=='raw' else format(flips.at[(r.axis,r.outcome),'block_flip_p'],'.3g')] for r in env('environment_genome_traits').itertuples() ])
qs=env('qaidam_summary');q=env('qaidam_associations')
rows=[];ex=[]
for mode,t in qs.groupby('mode'):
 label=r'50\%/80\%' if mode.startswith('original') else r'30\%/50\%'
 z=t[t.marker].iloc[0];y=t[~t.marker].iloc[0]
 rows.append([label,z.tested,z.q_tested_group_n_lt_05,f'{z.q_tested_group_min:.3f}',y.tested,y.q_tested_group_n_lt_05,f'{z.q_tested_pooled_min:.3f}'])
 for name,g in pd.read_csv('sorting_draft/results/loci_figure_examples.tsv',sep='\t').query('position==0').groupby('family'):
  w=q[(q['mode']==mode)&(q.family==g.protein_family.iloc[0])].iloc[0]
  ex.append([name if name.startswith('DUF') else 'ADH neighbour',label,w.carriers,f'{w.log_reported_EC_difference:.2f} ({w.ci_low:.2f} to {w.ci_high:.2f})' if w.tested else '--',f'{w.q_tested_group:.3f}' if w.tested else '--'])
table('qaidam',rows);table('qaidam_examples',ex)
r=Path('sorting_draft/results/generated/primary_rows.tex').read_text().splitlines()
for j,z in enumerate(get('benchmarks/precision_counts_sparse').query("version=='full'").itertuples()):
 d=r[j].split(' & ');d[3:5]=[f'{z.screen:,}',f'{z.tree:,}'];r[j]=' & '.join(d)
Path('revision/primary.tex').write_text('\n'.join(r)+'\n')
n={}
def number(k,x,fmt=','):
 n[k]=format(x,fmt)
v=get('benchmarks/precision_counts_sparse').query("version=='full'").set_index('contrast')
for key,val in [('screenTotal',v.loc['any','screen']),('treeTotal',v.loc['any','tree']),('screenDS',v.loc['DS','screen']),('treeKm',v.loc['km','tree']),('screenPairs',v.drop('any').screen.sum())]:number(key,val)
h=pd.read_csv('revision/habitat_tests_by_family.tsv.gz',sep='\t',index_col=0)
h=h[h[['q_RS','q_RD','q_DS','q_km']].min(axis=1).lt(.05)&h.cls.isin(['known function','match, no function'])]
number('matchedTotal',len(h))
number('matchedDifferent',sum(h.cls.eq('match, no function')!=h.class_release.eq('unassigned')))
d=get('annotations/neighbour_counts').query("definition=='release_no_informative_member'").set_index('rule')
for key,col in [('neighbourUnion','neighbour_or_marker'),('markerCount','marker_families'),('neighbourOverlap','both_neighbour_and_marker')]:number(key,d.loc['permissive',col])
t=get('annotations/categorical_fitness').query("cohort=='release_no_informative_member' and units=='target_best_hit'").set_index('rule')
w=get('annotations/heldout_calibration').query("definition=='release_no_informative_member' and scheme=='lineage_and_family'").set_index(['rule','thresholds'])
for rule,k in [('permissive','loose'),('strict','strict')]:
 number(k+'Count',d.loc[rule,'neighbour_families'])
 number(k+'Fit',t.loc[rule,'agreed']);number(k+'N',t.loc[rule,'compared'])
 number(k+'Rate',100*t.loc[rule,'agreement'],'.1f');number(k+'Expected',100*t.loc[rule,'independence'],'.1f')
 number(k+'P',t.loc[rule,'fisher_p'],'.3f')
 number(k+'Fixed',100*w.loc[(rule,'published'),'full_application_weighted_precision'],'.0f')
 number(k+'Nested',100*w.loc[(rule,'chosen'),'pooled_split_weighted_precision'],'.0f')
v=q[q.marker&q.tested].sort_values('p').iloc[0]
for k,col in [('qMarker','q_tested_group'),('qPool','q_tested_pooled'),('qWild','wild_score_q_tested_group')]:number(k,v[col],'.3f')
for row in env('conductivity_model_effects').query("model=='spatial_spline' and scheme=='broad_primary'").itertuples():
 k={'sodium_osmotic_points':'sodium','matched_east_markers_points':'control','matched_difference':'difference'}.get(row.outcome)
 if k:
  for j,x in [('Slope',row.slope_per_tenfold_ec),('Low',row.ci_low),('High',row.ci_high)]:number(k+j,x,'.3f' if k=='difference' else '.2f')
  number(k+'Flip',row.spatial_score_flip_p,'.2g')
for k,g in get('convergence').groupby('paired'):
 number('jointPaired' if k else 'jointKm',g[g.robust&g.all_campaigns].family.nunique())
z=get('paired').query("matched and desc=='YCII-related domain'").iloc[0]
for k,x in [('yciMean',z.points),('yciLow',z.low),('yciHigh',z.high)]:number(k,x,'.2f')
number('yciSites',z.sites)
for k,x in get('batch/union').iloc[0].items():number(k,x)
a=get('null/verified')
for k in ('matched','triple'):
 b=a.groupby('run')[k].sum()
 number(k+'Min',b.min());number(k+'Max',b.max())
 for c,v in a.groupby('contrast')[k]:
  number(k+c,v.median(),'g')
for k,r in zip(('all','stable','joint'),get('transect/verified').itertuples()):
 number(k+'KmKept',r.retained)
for j,r in enumerate(get('annotations/vote_check').itertuples()):
 number(('loose','strict')[j]+'Same',r.same)
u=get('leave_pair')
number('pairMin',u.delta.min(),'.3f');number('pairMax',u.delta.max(),'.3f')
assert ((u.low<0)&(u.high>0)).all()
for u in get('products/verified').itertuples():
 number('named'+u.group.capitalize(),u.named)
 number('unnamed'+u.group.capitalize(),u.unlabelled)
w=get('shared/results/recount')
number('habMax',int(w[(w.nplant==0)&(w.rule=='three')].maximum.max()))
p=w[(w.share==1)&(w.nplant>0)&(w.rule=='three')].precision
number('minPrec',100*p.min(),'.1f');number('maxPrec',100*p.max(),'.1f')
for r in w[(w.share==1)&(w.nplant>0)&w.rule.isin(['three','matched_pairs'])].itertuples():
 number(('prec' if r.rule=='three' else 'pair')+str(r.nplant),100*r.precision,'.1f')
 if r.nplant==100:number('hits'+r.rule.replace('_',''),r.hits,'g')
for r in get('shared/results/conditional_gate').query('share==1').itertuples():number('gain'+str(r.nplant),100*r.mean_gain,'.1f')
a=get('null/by_draw').groupby('run').stable.sum()
number('stableMin',int(a.min()));number('stableMax',int(a.max()))
number('stableLinks',len(get('convergence')))
number('observedLinks',get('benchmarks/precision_counts_sparse').query("version=='full' and contrast!='any'").triple.sum())
number('simulatedLinks',len(get('null/site_counts')))
tax=Path('revision/biology/results/taxa_rows.tex').read_text().splitlines()
counts=[int(l.split(' & ')[3].split('/')[0]) for l in tax]
assert len(counts)==11 and sum(counts)==577 and sum(sorted(counts)[-10:])==561
number('carrierRows',len(tax))
effects=Path('sorting_draft/results/generated/effect_rows.tex').read_text()
for old,new in [('Flagellum and motor','Flagellar or shared motor annotations'),('Siderophore ABC permeases (FecCD)','FecCD-family ABC permeases')]:
 assert '{'+new+'}' in Path('revision/biology/results/function_rows.tex').read_text()
 assert '{'+old+'}' in effects
 effects=effects.replace('{'+old+'}','{'+new+'}')
Path('revision/effect_rows.tex').write_text(''.join(x for x in effects.splitlines(True) if '{DUF421}' not in x))
u=get('products/verified').set_index('group').loc['emptyDomain']
number('stableNoDomain',u.families)
number('namedNoDomain',u.named)
e=env('conductivity_model_effects').query("scheme=='broad_primary'").set_index(['model','outcome'])
r=e.loc['spatial_spline_bulk_libraries','sodium_osmotic_points']
number('bulkEC',r.slope_per_tenfold_ec,'.2f')
number('bulkFlip',r.spatial_score_flip_p,'.3f')
for key,outcome in [('targetStd','sodium_osmotic'),('controlStd','matched_east_markers')]:
 number(key,e.loc[('spatial_spline',outcome),'slope_per_tenfold_ec'],'.3f')
m=env('conductivity_match_summary').set_index('scheme').loc['broad_primary']
for k in ['shared_carriers','union_carriers','n_targets','n_controls']:number(k,int(m[k]))
e=env('environment_genome_traits_spatial_check').set_index(['axis','outcome'])
for key,axis,out in [('acid','pH','frac_pi_lt5'),('temp','field_temperature_C','predicted_ogt_c'),('air','mean_air_temperature_C','predicted_ogt_c'),('hum','mean_relative_humidity_pct','predicted_ogt_c')]:
 r=e.loc[axis,out]
 number(key+'Flip',r.block_flip_p,'.3f')
 number(key+'Adj',r.block_flip_bh_q,'.3f')
 number(key+'Var',100*r.residual_variance_fraction,'.3f')
 number(key+'Count',int(r.n_genomes))
 for j,x in [('Slope',r.PIC_slope),('Low',r.PIC_ci_low),('High',r.PIC_ci_high)]:number(key+j,100*x if key=='acid' else x,'.2f' if key=='acid' else '.3f')
r=get('context/paired_locus_evidence').iloc[0]
q=get('context/ycii_sigma_occurrences')
assert set(q.focal_family)=={r.family}
number('yciSpecies',r.species)
number('yciOccurrences',r.occurrences)
number('yciSigma',len(q))
from expansion import generate
generate(get,number,table)
rank=get('rank/ranked')
prio=rank[rank.priority]
spatial=get('rank/spatial')
assert (spatial.single==6).all() and (spatial.span_n==82).all()
effects=pd.read_table('sorting_draft/results/effects/marker_effects.tsv')
for label in ['DUF305','DUF1003']:
 z=rank[rank.pfam.eq(label)].iloc[0]
 y=effects[(effects.family==z.family)&effects.variable.eq('km')].iloc[0]
 number(label+'Shift',round(abs(y.median_difference)))
 lo,hi=sorted([abs(y.ci_low),abs(y.ci_high)])
 number(label+'Lo',round(lo));number(label+'Hi',round(hi))
for key,val in dict(rankedFamilies=rank.family.nunique(),rankedLinks=len(rank),rankCut=prio.family.nunique(),rankKm=len(spatial),spanDraws=spatial.span_n.iloc[0],spanMin=spatial.span.min(),noEastRetain=spatial.omit_east.sum(),excludeRetain=get('flags/remove/comparison').retained.sum(),excludePriority=get('flags/remove/comparison').query('priority').retained.sum(),scoreRetain=get('flags/score/comparison').retained.sum()).items():number(key,val)
for key in ['screen','matched','priority']:
 y=get('rank/'+key)
 number(key+'Groups',y.holm.lt(.05).sum())
c=get('flags/campaign')
u=get('flags/even/comparison').query('priority')
assert set(u[u.pfam.isin(['DUF305','DUF1003'])&u.retained].pfam)=={'DUF305','DUF1003'}
for key,val in dict(campFirst=len(c),campTested=c.testable_even.sum(),campBoth=c.replicated.sum(),campTransect=u.query("variable=='km'").retained.sum(),campSoil=u.query("variable!='km'").retained.sum()).items():number(key,val)
Path('revision/numbers.json').write_text(json.dumps(n,indent=2)+'\n')
Path('revision/numbers.tex').write_text(''.join(r'\expandafter\def\csname Result@'+k+r'\endcsname{'+x+'}\n' for k,x in n.items()))
