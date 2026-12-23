"""Descriptive follow-up of the Northwest China comparison. Run after primary.py; inputs are the compact tables in this directory.
The primary statistic (all genomes, all locations, one-degree blocks, markers alone) was fixed in plan.md before read mapping.
Everything else here is descriptive."""
import pandas as pd,numpy as np
from pathlib import Path
from scipy import stats
here=Path(__file__).resolve().parent
p=pd.read_table(here/'candidate_pairs.tsv').set_index('block')
e=pd.read_table(here/'exclusions.tsv').set_index('genome')
f=pd.read_table(here/'families.tsv').set_index('family')
a=pd.read_table(here/'depth.tsv.gz',index_col=0)[e.index]
z=pd.read_table(here/'presence.tsv.gz',header=None)
pres=pd.crosstab(z[0],z[1]).reindex(index=e.index,columns=list(f.index)+list(f.control),fill_value=0)
ani=pd.read_table(here/'ani.tsv');ani['china']=ani.Query_file.map(lambda x:Path(x).stem)
e['no_hit']=~e.index.isin(set(ani.china))
e['no_hit_distinct']=e.no_hit&e.distinct_label
def flip(v,blocks):
 v=v.groupby(blocks).sum().to_numpy()/len(blocks)
 if len(v)<=17:
  null=(2*((np.arange(2**len(v))[:,None]>>np.arange(len(v)))&1)-1)@v;return len(v),(null>=v.sum()-1e-14).mean()
 null=np.random.default_rng(20261221).choice([-1,1],(99999,len(v)))@v
 return len(v),(1+(null>=v.sum()-1e-14).sum())/100000
rows=[];per={}
masks={'full':np.ones(len(e),bool),'no_ani95':e.no_detected_match.values,'distinct_label_only':e.distinct_label.values,'no_detected_similarity':e.no_hit.values,'no_similarity_distinct_label':e.no_hit_distinct.values}
xy=np.array([list(map(float,x.split('_'))) for x in p.index])
blocks=pd.Series(['_'.join(map(str,r)) for r in np.floor(xy)],index=p.index)
for what,mask in masks.items():
 b=a.loc[:,mask];b=b.div(b.sum(axis=1),axis=0);t=b@pres.loc[mask]
 root=t.loc[p.run_root].set_axis(p.index);bulk=t.loc[p.run_bulk].set_axis(p.index)
 ch=root-bulk;ok=((root+bulk)>0).sum()>=15
 m=ch[f.index].mul(f.direction);c=ch[f.control].set_axis(f.index,axis=1).mul(f.direction)
 vm=ok[f.index].values;vc=vm&ok[f.control].values
 per[what]=pd.DataFrame({'marker':m.mean().where(vm),'control':c.mean().where(vc),'root':root[f.index].mean(),'bulk':bulk[f.index].mean()})
 for name,sel in [('all',f.direction!=0),('root_associated',f.direction>0),('subsurface_associated',f.direction<0)]:
  for mode,d in [('marker',m.loc[:,vm&sel.values]),('control',c.loc[:,vc&sel.values]),('minus_control',(m-c).loc[:,vc&sel.values])]:
   if d.shape[1]==0:continue
   v=d.mean();n,pv=flip(d.mean(axis=1),blocks)
   rows.append([what,int(mask.sum()),name,mode,d.shape[1],int((v>0).sum()),int((v<0).sum()),d.mean(axis=1).mean(),v.median(),int((d.mean(axis=1)>0).sum()),len(d),n,pv])
out=pd.DataFrame(rows,columns='genomes n_genomes families contrast eligible concordant discordant mean_difference median_family_difference locations_positive locations blocks one_sided_p'.split())
out.to_csv(here/'followup.tsv',sep='\t',index=False)
old=pd.read_table(here/'contrasts.tsv').query('subset=="all" and degrees==1')
chk=out.query('families=="all" and contrast!="control"').merge(old,on=['genomes','contrast'])
assert len(chk)==6 and (chk.eligible_x==chk.eligible_y).all() and (chk.concordant==chk.positive).all() and np.allclose(chk.mean_difference_x,chk.mean_difference_y) and np.allclose(chk.one_sided_p_x,chk.one_sided_p_y)
q=pd.read_table(here/'eq_markers.tsv').set_index('family').loc[f.index]
tab=f.join(q.rename(columns={'t_RD':'screen_t','t_RD_tree':'tree_t','n_species':'species','stab_RD':'stable_share','priority_RD':'priority'})[['screen_t','tree_t','species','dark','cls','cog','ko','desc','pfam','stable_share','priority']])
for k,v in per.items():
 if k in('full','no_ani95','distinct_label_only'):tab[k+'_marker']=v.marker;tab[k+'_control']=v.control
tab['root_share']=per['full'].root;tab['bulk_share']=per['full'].bulk
tab.to_csv(here/'family_results.tsv',sep='\t')
v=tab.dropna(subset=['full_marker'])
r=stats.spearmanr(v.screen_t.abs(),v.full_marker)
strong=v[v.screen_t.abs()>=v.screen_t.abs().median()]
summary={'spearman_strength_effect':r.statistic,'spearman_p':r.pvalue,'upper_half_concordant':int((strong.full_marker>0).sum()),'upper_half_n':len(strong),
 'stable_concordant':int((v[v.stable_share>=.9].full_marker>0).sum()),'stable_n':int((v.stable_share>=.9).sum()),
 'genomes_no_hit':int(e.no_hit.sum()),'genomes_no_hit_distinct':int(e.no_hit_distinct.sum())}
pd.Series(summary).to_csv(here/'followup_summary.tsv',sep='\t',header=False)
print(out.to_string());print(summary)
