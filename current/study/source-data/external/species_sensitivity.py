"""Sensitivity of the comparison among related species (descriptive, after the planned analysis).
Variants: genus-name restriction (planned diagnostic), comparison within named genera, detection in both samples,
shares of all reads, the two aridity classes, and all testable matched families."""
import pandas as pd,numpy as np
from pathlib import Path
here=Path(__file__).resolve().parent
p=pd.read_table(here/'candidate_pairs.tsv').set_index('block')
e=pd.read_table(here/'exclusions.tsv').set_index('genome')
f=pd.read_table(here/'families.tsv').set_index('family')
g=pd.read_table(here/'genomes.tsv').set_index('genome').loc[e.index]
a=pd.read_table(here/'depth.tsv.gz',index_col=0)[e.index]
z=pd.read_table(here/'presence.tsv.gz',header=None)
pres=pd.crosstab(z[0],z[1]).reindex(index=e.index,columns=list(f.index)+list(f.control),fill_value=0).clip(upper=1)
mp=pd.read_table(here/'mapping.tsv').set_index('run')
ani=pd.read_table(here/'ani.tsv');e['no_hit']=~e.index.isin(set(ani.Query_file.map(lambda x:Path(x).stem)))
def rank(t,keep):
 r=[x for x in t.split(';') if len(x)>3 and x[0] in keep];return r[-1] if r else None
g['stratum']=g.taxonomy.map(lambda t:rank(t,'dpcof'))
g['genus']=g.taxonomy.str.extract(r';(g__[^;]+)',expand=False)
# common classification: the 1,701 genomes classified with GTDB release 232, the release of the Rub' al-Khali catalogue
t232=pd.read_table(here/'taxonomy_r232.tsv').set_index('genome').classification.reindex(g.index)
g['stratum232']=t232.map(lambda t:rank(t,'dpcof'));g['genus232']=t232.str.extract(r';(g__[^;]+)',expand=False)
eq=set(open(here/'eq_genera_r232.txt').read().split());absent232=(g.genus232.notna()&~g.genus232.isin(eq)).values
xy=np.array([list(map(float,x.split('_'))) for x in p.index])
cells=pd.factorize(pd.Series(['_'.join(map(str,r)) for r in np.floor(xy)]))[0]
signs=np.random.default_rng(20261223).choice([-1.,1.],(99999,cells.max()+1))[:,cells]
dirs=f.direction;rows=[]
def run(label,mask=None,strata='stratum',minsites=10,both=False,total=False,keep=None):
 mask=np.ones(len(e),bool) if mask is None else np.asarray(mask)
 if strata.startswith('genus'):mask=mask&g[strata].notna().values
 b=a.loc[:,mask]
 b=b.div(mp.primary_reads.reindex(b.index),axis=0) if total else b.div(b.sum(axis=1),axis=0)
 r=b.loc[p.run_root].to_numpy();k=b.loc[p.run_bulk].to_numpy()
 if keep is not None:r=r[keep];k=k[keep]
 det=((r>0)&(k>0)) if both else ((r>0)|(k>0))
 eps=1e-6*(np.median(b.to_numpy().sum(1)) if total else 1)
 D=np.where(det,np.log10(r+eps)-np.log10(k+eps),0.);n=det.sum(0);ok=n>=minsites
 D=D[:,ok]/n[ok];gg=g.loc[mask][ok];P=pres.loc[mask][ok];st=gg[strata].to_numpy()
 X=np.column_stack([pd.get_dummies(gg[strata]).to_numpy(float),gg.completeness,gg.contamination,np.log(gg.length/(gg.completeness/100))])
 Q,_=np.linalg.qr(X);R=lambda v:v-Q@(Q.T@v)
 def W(cols):
  out={}
  for c in cols:
   x=P[c].to_numpy(float)
   if x.sum()<5 or (1-x).sum()<5:continue
   v=pd.Series(x).groupby(st).agg(['min','max'])
   if (v['min']!=v['max']).sum()<3:continue
   rx=R(x);out[c]=R(rx)/(rx@rx)
  return out
 Wm=W(f.index);Wc=W(f.control);sg=signs if keep is None else signs[:,keep]
 # species-level null: adjusted preferences permuted within groups (the weights already carry the adjustment)
 ry=R(D.sum(0));prm=np.random.default_rng(20261224);idx=[np.flatnonzero(st==u) for u in pd.unique(st)];Y=np.tile(ry,(9999,1))
 for i in range(len(Y)):
  for ix in idx:
   if len(ix)>1:Y[i,ix]=ry[prm.permutation(ix)]
 for name,sel in [('all',dirs!=0),('root_associated',dirs>0),('subsurface_associated',dirs<0)]:
  ms=[m for m in Wm if sel[m]];bo=[m for m in ms if f.control[m] in Wc];ac=[m for m in f.index if sel[m] and f.control[m] in Wc]
  for mode,vec,keys in [('marker',lambda m:dirs[m]*Wm[m],ms),('control',lambda m:dirs[m]*Wc[f.control[m]],bo),('minus_control',lambda m:dirs[m]*(Wm[m]-Wc[f.control[m]]),bo),('all_testable_controls',lambda m:dirs[m]*Wc[f.control[m]],ac)]:
   if not keys:continue
   C=np.array([vec(m) for m in keys]);per=C@D.sum(0);loc=D@C.mean(0)
   pp=(1+((Y@C.mean(0))>=per.mean()-1e-14).sum())/(len(Y)+1)
   rows.append([label,int(ok.sum()),name,mode,len(keys),int((per>0).sum()),per.mean(),(1+((sg@loc)>=loc.sum()-1e-14).sum())/100000,pp])
run('reference')
run('reference_5',minsites=5)
run('genus_names_absent',e.distinct_label.values)
run('genus_names_absent_5',e.distinct_label.values,minsites=5)
run('within_named_genera',strata='genus')
run('within_named_genera_no_ani95',e.no_detected_match.values,strata='genus')
run('r232_reference',strata='stratum232')
run('r232_genus_absent',absent232,strata='stratum232')
run('r232_genus_absent_5',absent232,strata='stratum232',minsites=5)
run('r232_within_genera',strata='genus232')
run('r232_within_genera_genus_absent_5',absent232,strata='genus232',minsites=5)
run('both_detected_10',both=True)
run('both_detected_5',both=True,minsites=5)
run('share_of_all_reads',total=True)
run('arid',keep=(p.site_root=='AR').values,minsites=5)
run('hyper_arid',keep=(p.site_root=='HR').values,minsites=5)
out=pd.DataFrame(rows,columns='variant species families contrast testable concordant mean_slope one_sided_p permutation_p'.split())
out.to_csv(here/'species_sensitivity.tsv',sep='\t',index=False)
print(out[(out.families=='all')|(out.variant=='reference')].to_string())
