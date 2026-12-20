"""Cross-check release, new controls and annotation results. Produce priority tables and Figure 4."""
from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt
from matplotlib.patches import FancyArrow
from importlib.metadata import version
import sys
d=Path(__file__).parent
read=lambda path,**kw:pd.read_table(d/path,**kw)
(d/'requirements-revision.txt').write_text('# Python '+sys.version.split()[0]+'\n'+''.join(x+'=='+version(x).split('+')[0]+'\n' for x in ['numpy','scipy','pandas','biopython','matplotlib','openpyxl']))
a=read('habitat_tests_by_family.tsv.gz',index_col=0)
b=read('profiles/results/joint_associations.tsv').query('joint_gate==1').copy()
z=read('resampling/zeros.tsv')
h=read('resampling/site_support.tsv')
x=read('resampling/transect_resampling_compare.tsv').set_index('family')
out=[]
for k in ['RS','RD','DS','km']:
 v=a['habitat_marker_'+k]
 assert set(a[v].index)==set(h[h.variable==k].family)
 assert (a['batch_retained_'+k]<=v).all()
 p=a['priority_'+k]
 assert (p<=a['batch_retained_'+k]).all()
 m=h[h.variable==k].set_index('family')
 out.append([int(v.sum()),int(a['batch_retained_'+k].sum()),int(m.weighted.ge(.9).sum()),int(m.distinct.ge(.9).sum()),int(a['joint_'+k].sum()),int(p.sum())])
print(out)
assert a.priority_any.sum()==30 and a.joint_any.sum()==39
for f in ['priority','batch_retained','distinct']:
 b[f]=[a.at[r.family,f+'_'+r.variable] for r in b.itertuples()]
b['block_distinct']=b.family.map(x.unique)
b=b.merge(z.pivot(index=['family','variable'],columns='draw',values='kept'),how='left',on=['family','variable'])
b.rename(columns={0:'unrounded',301:'pseudocount_1e5_inverse',302:'pseudocount_1e7_inverse',303:'both_detected',304:'binary_detection'}).to_csv(d/'prioritisation.tsv',sep='\t',index=False)
print(b[b.priority].groupby('variable').size(),b[b.priority&b.release_unassigned][['variable','pfam']],flush=True)
print('zeros',b.query("priority and variable!='km'")[[301,302,303,304]].sum())
print('detection',b[b.pfam.isin(['Chrome_Resist','YCII'])][['variable','pfam',301,302,303,304]])
print(z[z.kept].groupby('draw').family.nunique())
print(a.filter(regex='^batch_retained_(RS|RD|DS)$').any(axis=1).sum())
print('batch intersection',b.batch_retained.sum())
def lines(rows):return ''.join(' & '.join(map(str,row))+r' \\'+'\n' for row in rows)
(d/'priority_counts.tex').write_text(lines([[n]+r for n,r in zip(['R/S','R/D','D/S','Transect'],out)]))
fig,(ax,plot)=plt.subplots(2,1,figsize=(6.65,5.1),height_ratios=[1,1.08],layout='constrained')
navy='#183F59';teal='#087E78';gold='#BD572A'
ax.set(xlim=(0,10),ylim=(0,4.7));ax.axis('off')
ax.text(.01,4.28,'a    Genes adjacent on the same strand',fontsize=10,fontweight='bold')
h=read('order/results/broad.tsv')
h=h[h.family.str.endswith('_20')]
for i,(genes,t) in enumerate([(['Cytochrome c','COG3544','COG3544'],'29 of 64 cytochromes'),(['COG3544','COG3544','Cytochrome c'],'9 of 64 cytochromes'),(['DGPF / YciI','ECF42-like'],'39 of 52 YciI copies')]):
 if i<2:assert int(t.split()[0])==sum(h[str(1-2*i)].eq('COG3544')&h[str(2-4*i)].eq('COG3544'))
 y=3.45-i*1.25
 for j,name in enumerate(genes):
  col=teal if name in ['COG3544','ECF42-like'] else navy
  ax.add_patch(FancyArrow(.05+2.09*j,y,2,0,width=.66,head_width=.86,head_length=.21,length_includes_head=True,color=col))
  ax.text(.95+2.09*j,y,name,va='center',ha='center',color='white',fontsize=8)
 ax.text(6.48,y,t,va='center',fontsize=9)
plot.set_title('b    Relative abundance of carriers and extract DNA',loc='left',fontsize=10,fontweight='bold')
dna=read('order/results/dna.tsv').query('mode=="clean"').sort_values(['variable','logratio'])
for j,r in enumerate(dna.itertuples()):
 plot.plot([r.logratio,r.scaled],[j,j],color='#aabec3',lw=1.2,zorder=1)
plot.scatter(dna.logratio,range(len(dna)),c=navy,s=17,label='Read share',zorder=3)
plot.scatter(dna.scaled,range(len(dna)),c=gold,s=16,marker='D',label='Read share × DNA concentration',zorder=3)
plot.axvline(0,color='#48626c',lw=1,ls=':')
plot.axhline(8.5,color='#ccd6d9',lw=1)
plot.set_yticks([4,11],['Subsurface','Surface'],fontsize=8)
plot.set_xlabel('Median log₂ ratio of root-adjacent soil to the indicated compartment',fontsize=9)
plot.tick_params(axis='x',labelsize=8)
plot.spines[['top','left','right']].set_visible(False)
plot.legend(loc='lower center',bbox_to_anchor=(.5,-.51),ncol=2,fontsize=8,frameon=False)
rows=[]
for nm,k,tag,partner in [('DUF305','km','DUF305','East'),('DUF1003','km','DUF1003','West'),('Cytochrome c','km','Cytochrom_C,Cytochrome_CBB3','East'),('ChrB C-terminal','RD','Chrome_Resist','Subsurface'),('DGPF / YciI','RS','YCII','Root-adjacent')]:
 r,=list(b[(b.pfam==tag)&(b.variable==k)].itertuples())
 block=round(r.block_distinct*100) if k=='km' else None
 site=round(r.distinct*100)
 rows.append([nm,partner,f'{r.species} ({r.phyla})',site,block if block!=None else '--','Yes' if r.priority else 'No'])
fig.savefig(d/'loci.pdf')
(d/'examples.tex').write_text(lines(rows))
q=read('thinning/transect_thinning/counts.tsv')
print(q.groupby('mode').original_retained.agg(['median','size']))
g=read('genera/results/call_evidence.tsv.gz')
assert (g.n_genera==g.assigned_genera+g.genus_unassigned_carriers).all()
for k in ['release_unassigned','sequence_dark','known_single_cog']:
 for rule in ['permissive','strict']:
  u=g[g[k]&g[rule]]
  print(k,rule,len(u),sum(u.assigned_genera>=5),sum(u.all_carriers_assigned),sum(u.no_assigned_genus),sum(u.habitat_marker&u.all_carriers_assigned))
u=read('baselines/results/matched_target_predictions.tsv.gz')
for v in ['vote','single_neighbour','pfam']:
 print(v,u.assign(correct=u.truth==u[v]).groupby(['rule','split','lineage']).correct.mean().groupby('rule').mean())
assert u.query("rule=='strict'").eval("vote==single_neighbour",engine="python").all()
print(read('transfer/transfer_control.tsv').groupby('contrast').correct.agg(['first','median']))
t=read('oxidase/adjacent_occurrences.tsv')
assert len(t)==64 and set(t.focal_gene)==set(t.partner_gene) and t.same_strand.all()
print(t[t.focal_family.str.endswith('_21')].partner_pfam.value_counts())
r=read('adjusted_transfer/results/summary.tsv').query("mode=='log_adjusted'").set_index(['group','contrast','rule'])
rows=[]
for group,label in [('member_filtered','Unassigned'),('assigned','Assigned')]:
 for k in ('RS','RD','DS'):
  v=r.loc[(group,k,'cross')]
  rows.append([label,'/'.join(k),int(v.sites),'--',int(v.correct),int(r.loc[(group,k,'omit_largest'),'correct']),v.p,v.holm_member_and_assigned])
(d/'transfer/adjusted_rows.tex').write_text(lines(rows))
t=read('../sorting_draft/results/shortlist/tracegas_group1l_neighbours.tsv')
j=t.merge(read('annotations/reconciled_families.tsv.gz',usecols=['og','release_unassigned']),left_on='family',right_on='og',validate='one_to_one')
assert len(j)==24 and j.release_unassigned.sum()==21 and j[j.release_unassigned].desc.str.contains('DUF948').sum()==6
v=read('products/evidence/master_products.tsv.gz')
v=v[v.family.str.endswith('::48PRr1_1365832_18')]
assert len(v)==368 and v['product'].str.contains('MYXO-CTERM').sum()==184 and v['product'].str.contains('DUF2867').sum()==77
