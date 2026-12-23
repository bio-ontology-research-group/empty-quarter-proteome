"""Gene content as a predictor of species preference in Northwest China. For each species detected at ten or more
locations, the score is the number of root-associated Rub' al-Khali markers it carries minus the number of
subsurface-associated markers. Score and preference are adjusted for taxonomic group, completeness, contamination and
estimated genome size, as in the comparison among related species. The matched score uses the matched families with the
direction of their markers. P values permute adjusted preferences among species within taxonomic groups (9,999).
Run with the argument rebuilt for the markers of the rebuilt screen.
The second part correlates, across testable families, the Rub' al-Khali statistic with the slope in Northwest China."""
import sys
import pandas as pd,numpy as np
from pathlib import Path
from scipy.stats import spearmanr,rankdata
here=Path(__file__).resolve().parent
p=pd.read_table(here/'candidate_pairs.tsv').set_index('block')
e=pd.read_table(here/'exclusions.tsv').set_index('genome')
CLEAN=len(sys.argv)>1 and sys.argv[1]=='rebuilt';pre='clean_' if CLEAN else ''
f=pd.read_table(here/(pre+'families.tsv')).set_index('family')
g=pd.read_table(here/'genomes.tsv').set_index('genome').loc[e.index]
a=pd.read_table(here/'depth.tsv.gz',index_col=0)[e.index]
z=pd.read_table(here/(pre+'presence.tsv.gz'),header=None)
pres=pd.crosstab(z[0],z[1]).reindex(index=e.index,columns=list(f.index)+list(f.control),fill_value=0).clip(upper=1)
ani=pd.read_table(here/'ani.tsv');e['no_hit']=~e.index.isin(set(ani.Query_file.map(lambda x:Path(x).stem)))
rank=lambda t,k:[x for x in t.split(';') if len(x)>3 and x[0] in k]
g['stratum']=g.taxonomy.map(lambda t:rank(t,'dpcof')[-1]);g['genus']=g.taxonomy.map(lambda t:(rank(t,'g') or [''])[0])
t232=pd.read_table(here/'taxonomy_r232.tsv').set_index('genome').classification.reindex(g.index)
g['stratum232']=t232.map(lambda t:rank(t,'dpcof')[-1]);g['genus232']=t232.map(lambda t:(rank(t,'g') or [''])[0])
eq=set(open(here/'eq_genera_r232.txt').read().split());absent232=((g.genus232!='')&~g.genus232.isin(eq)).values
q=f[['screen_t']].rename(columns={'screen_t':'t_RD'}) if CLEAN else pd.read_table(here/'eq_markers.tsv').set_index('family')
d=f.direction;rng=np.random.default_rng(20261224);NP=9999;rows=[];fr=[]
for what,mask,group in [('full',np.ones(len(e),bool),'stratum'),('no_ani95',e.no_detected_match.values,'stratum'),('no_detected_similarity',e.no_hit.values,'stratum'),('within_named_genera',(g.genus!='').values,'genus'),('r232_reference',np.ones(len(e),bool),'stratum232'),('r232_within_genera',(g.genus232!='').values,'genus232'),('r232_genus_absent',absent232,'stratum232')]:
 b=a.loc[:,mask];b=b.div(b.sum(axis=1),axis=0)
 r=b.loc[p.run_root].to_numpy();k=b.loc[p.run_bulk].to_numpy();det=(r>0)|(k>0)
 n=det.sum(0);ok=n>=10;pref=(np.where(det,np.log10(r+1e-6)-np.log10(k+1e-6),0.).sum(0)/np.maximum(n,1))[ok]
 gg=g.loc[mask][ok];P=pres.loc[mask][ok];st=gg[group].to_numpy()
 X=np.column_stack([pd.get_dummies(gg[group]).to_numpy(float),gg.completeness,gg.contamination,np.log(gg.length/(gg.completeness/100))])
 Q,_=np.linalg.qr(X);R=lambda v:v-Q@(Q.T@v)
 ry=R(pref);idx=[np.flatnonzero(st==s) for s in np.unique(st)]
 Y=np.empty((NP,len(ry)))
 for i in range(NP):
  y=ry.copy()
  for ix in idx:
   if len(ix)>1:y[ix]=ry[rng.permutation(ix)]
  Y[i]=y
 sm=P[f.index].to_numpy(float)@d.to_numpy();sc=P[f.control].to_numpy(float)@d.to_numpy()
 nroot=P[f.index[d>0]].to_numpy().sum(1);nsub=P[f.index[d<0]].to_numpy().sum(1)
 unit=lambda v:R(v)/np.linalg.norm(R(v))
 um,uc=unit(sm),unit(sc);ny=np.linalg.norm(ry)
 for lab,u in [('marker',um),('matched',uc),('marker_minus_matched',um-uc)]:
  obs=u@ry/ny;null=Y@u/ny
  rows.append([what,len(ry),lab,obs,(1+(null>=obs-1e-14).sum())/(NP+1)])
 if what=='full':
  # effect size: adjusted preference of species in the upper and lower third of the adjusted score
  rs=R(sm);lo,hi=np.quantile(rs,[1/3,2/3]);eff=ry[rs>=hi].mean()-ry[rs<=lo].mean()
  null=Y[:,rs>=hi].mean(1)-Y[:,rs<=lo].mean(1)
  rows.append([what,len(ry),'upper_minus_lower_third_log10',eff,(1+(null>=eff-1e-14).sum())/(NP+1)])
  rows.append([what,len(ry),'median_root_markers_per_species',float(np.median(nroot)),np.nan]);rows.append([what,len(ry),'median_subsurface_markers_per_species',float(np.median(nsub)),np.nan])
  pd.DataFrame({'genome':gg.index,'stratum':st,'root_markers':nroot,'subsurface_markers':nsub,'score':sm,'matched_score':sc,'adjusted_score':rs,'adjusted_matched_score':R(sc),'preference':pref,'adjusted_preference':ry}).to_csv(here/(pre+'prediction_species.tsv'),sep='\t',index=False)
  # families: Rub' al-Khali statistic against the slope in Northwest China
  C=[];t=[]
  for m in f.index:
   x=P[m].to_numpy(float)
   if x.sum()<5 or (1-x).sum()<5:continue
   v=pd.Series(x).groupby(st).agg(['min','max'])
   if (v['min']!=v['max']).sum()<3:continue
   rx=R(x);C.append(rx/(rx@rx));t.append(q.t_RD[m])
  C=np.array(C);t=np.array(t);slope=C@ry;null=Y@C.T
  for lab,sel in [('all',np.ones(len(t),bool)),('root_associated',t>0),('subsurface_associated',t<0)]:
   rt=rankdata(t[sel]);rt=(rt-rt.mean())/rt.std()
   cor=lambda S:((np.apply_along_axis(rankdata,1,S)-(sel.sum()+1)/2)@rt)/len(rt)/np.apply_along_axis(rankdata,1,S).std(1)
   obs=cor(slope[None,sel])[0];nl=cor(null[:,sel])
   fr.append([lab,int(sel.sum()),obs,(1+(nl>=obs-1e-14).sum())/(NP+1)])
o=pd.DataFrame(rows,columns='genomes species quantity value permutation_p'.split());o.to_csv(here/(pre+'prediction.tsv'),sep='\t',index=False)
ff=pd.DataFrame(fr,columns='families testable spearman permutation_p'.split());ff.to_csv(here/(pre+'prediction_families.tsv'),sep='\t',index=False)
print(o.to_string());print(ff.to_string())
