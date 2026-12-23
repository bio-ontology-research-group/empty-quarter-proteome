"""Rebuilt screen (same-batch comparisons, flagged genomes excluded): the 189 root versus subsurface markers.
Species-level null for the comparison among related species: adjusted preferences are permuted among species
within taxonomic groups (9,999 permutations), keeping gene content and covariates. This tests the association between
family presence and habitat preference across species. The sign assignment to locations in species_test.py tests
whether the mean difference between rhizosphere and bulk soil is consistent across locations."""
import pandas as pd,numpy as np
from pathlib import Path
from scipy.stats import false_discovery_control
here=Path(__file__).resolve().parent
p=pd.read_table(here/'candidate_pairs.tsv').set_index('block')
e=pd.read_table(here/'exclusions.tsv').set_index('genome')
f=pd.read_table(here/'clean_families.tsv').set_index('family')
g=pd.read_table(here/'genomes.tsv').set_index('genome').loc[e.index]
a=pd.read_table(here/'depth.tsv.gz',index_col=0)[e.index]
z=pd.read_table(here/'clean_presence.tsv.gz',header=None)
pres=pd.crosstab(z[0],z[1]).reindex(index=e.index,columns=list(f.index)+list(f.control),fill_value=0).clip(upper=1)
ani=pd.read_table(here/'ani.tsv');e['no_hit']=~e.index.isin(set(ani.Query_file.map(lambda x:Path(x).stem)))
g['stratum']=g.taxonomy.map(lambda t:[x for x in t.split(';') if len(x)>3 and x[0] in 'dpcof'][-1])
f['original_rd']=f.index.isin(pd.read_table(here/'families.tsv').family);dirs=f.direction;rng=np.random.default_rng(20261223);NP=9999;rows=[];fam=None
for what,mask in [('full',np.ones(len(e),bool)),('no_ani95',e.no_detected_match.values),('no_detected_similarity',e.no_hit.values)]:
 b=a.loc[:,mask];b=b.div(b.sum(axis=1),axis=0)
 r=b.loc[p.run_root].to_numpy();k=b.loc[p.run_bulk].to_numpy();det=(r>0)|(k>0)
 n=det.sum(0);ok=n>=10;pref=(np.where(det,np.log10(r+1e-6)-np.log10(k+1e-6),0.).sum(0)/np.maximum(n,1))[ok]
 gg=g.loc[mask][ok];P=pres.loc[mask][ok];st=gg.stratum.to_numpy()
 X=np.column_stack([pd.get_dummies(gg.stratum).to_numpy(float),gg.completeness,gg.contamination,np.log(gg.length/(gg.completeness/100))])
 Q,_=np.linalg.qr(X);R=lambda v:v-Q@(Q.T@v)
 def W(cols):
  out={}
  for c in cols:
   x=P[c].to_numpy(float)
   if x.sum()<5 or (1-x).sum()<5:continue
   v=pd.Series(x).groupby(st).agg(['min','max'])
   if (v['min']!=v['max']).sum()<3:continue
   rx=R(x);out[c]=rx/(rx@rx)
  return out
 Wm=W(f.index);Wc=W(f.control);ry=R(pref)
 idx=[np.flatnonzero(st==s) for s in np.unique(st)]
 Y=np.empty((NP,len(ry)))
 for i in range(NP):
  y=ry.copy()
  for ix in idx:
   if len(ix)>1:y[ix]=ry[rng.permutation(ix)]
  Y[i]=y
 for name,sel in [('all',dirs!=0),('root_associated',dirs>0),('subsurface_associated',dirs<0)]:
  ms=[m for m in Wm if sel[m]];bo=[m for m in ms if f.control[m] in Wc]
  for mode,vec,keys in [('marker',lambda m:dirs[m]*Wm[m],ms),('control',lambda m:dirs[m]*Wc[f.control[m]],bo),('minus_control',lambda m:dirs[m]*(Wm[m]-Wc[f.control[m]]),bo)]:
   C=np.array([vec(m) for m in keys]);obs=C@ry;null=Y@C.T
   pv=(1+(null.mean(1)>=obs.mean()-1e-14).sum())/(NP+1)
   rows.append([what,int(ok.sum()),name,mode,len(keys),int((obs>0).sum()),obs.mean(),pv])
   if what=='full' and name=='all' and mode in('marker','control'):
    pf=(1+(null>=obs-1e-14).sum(0))/(NP+1)
    d=pd.DataFrame({'contrast':mode,'family':keys,'signed_slope':obs,'permutation_p':pf,'permutation_q':false_discovery_control(pf)})
    fam=d if fam is None else pd.concat([fam,d])
out=pd.DataFrame(rows,columns='genomes species families contrast testable concordant mean_slope permutation_p'.split())
out.to_csv(here/'clean_species_permutation.tsv',sep='\t',index=False);fam.to_csv(here/'clean_species_permutation_by_family.tsv',sep='\t',index=False)
print(out.to_string())
for mode in ['marker','control']:
 d=fam[fam.contrast==mode];print(mode,len(d),'p<.05',int((d.permutation_p<.05).sum()),'q<.05',int((d.permutation_q<.05).sum()),'q<.1',int((d.permutation_q<.1).sum()))
for lab,sel in [('markers of both builds',f.original_rd),('markers of the rebuild alone',~f.original_rd)]:
 d=fam[(fam.contrast=='marker')&fam.family.isin(f.index[sel])];print(lab,len(d),int((d.signed_slope>0).sum()),d.signed_slope.mean())
