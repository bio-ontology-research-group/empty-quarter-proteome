"""Phylogenetically independent contrasts for the comparison in Northwest China. Trees: FastTree (WAG, gamma) on the
GTDB-Tk v2.7.2 alignments of the bacterial (bac120) and archaeal (ar53) marker proteins of the 1,701 genomes
(tree.sbatch), rooted at the midpoint. Species at ten or more locations are kept. Contrasts of preference, family
presence and genome score are computed after transforming the trees with Pagel's lambda, fitted to the preference
contrasts by restricted likelihood, standardised by branch length, and cleared of the
contrasts of completeness, contamination and log genome size by regression through the origin. A family is testable
with five carriers, five non-carriers and ten non-zero presence contrasts. P values assign a random sign to each
preference contrast (9,999 assignments), jointly for all families."""
import sys
import numpy as np,pandas as pd
from pathlib import Path
from io import StringIO
from Bio import Phylo
from scipy.stats import false_discovery_control
sys.setrecursionlimit(100000)
here=Path(__file__).resolve().parent
p=pd.read_table(here/'candidate_pairs.tsv').set_index('block')
e=pd.read_table(here/'exclusions.tsv').set_index('genome')
f=pd.read_table(here/'families.tsv').set_index('family')
g=pd.read_table(here/'genomes.tsv').set_index('genome').loc[e.index]
a=pd.read_table(here/'depth.tsv.gz',index_col=0)[e.index]
z=pd.read_table(here/'presence.tsv.gz',header=None)
pres=pd.crosstab(z[0],z[1]).reindex(index=e.index,columns=list(f.index)+list(f.control),fill_value=0).clip(upper=1)
d=f.direction;NP=9999;rng=np.random.default_rng(20261227)
b=a.div(a.sum(axis=1),axis=0);r=b.loc[p.run_root].to_numpy();k=b.loc[p.run_bulk].to_numpy();det=(r>0)|(k>0)
n=det.sum(0);ok=pd.Series(n>=10,index=e.index)
pref=pd.Series(np.where(det,np.log10(r+1e-6)-np.log10(k+1e-6),0.).sum(0)/np.maximum(n,1),index=e.index)
cov=pd.DataFrame({'c':g.completeness,'x':g.contamination,'s':np.log(g.length/(g.completeness/100))})
traits=pd.concat([pref.rename('pref'),cov,pres.astype(float),(pres[f.index].to_numpy(float)@d.to_numpy()*pd.Series(1,index=e.index)).rename('score'),
                  (pres[f.control].to_numpy(float)@d.to_numpy()*pd.Series(1,index=e.index)).rename('cscore')],axis=1)
traits=traits.loc[:,~traits.columns.duplicated()]
cache={}
def contrasts(path,lam,cols=None):
 if path not in cache:
  t=Phylo.read(path,'newick');t.root_at_midpoint();cache[path]=(t,t.depths())
 t,depth=cache[path]
 name=lambda x:x if x in traits.index else 'li2026__'+x
 tips={x.name:name(x.name) for x in t.get_terminals()}
 use={v for v in tips.values() if v in ok.index and ok[v]}
 V=(traits if cols is None else traits[cols]).to_numpy();pos={i:j for j,i in enumerate(traits.index)};C=[];L=[]
 def walk(c):
  bl=max(c.branch_length or 0,1e-6)
  if c.is_terminal():
   m=tips[c.name];return (V[pos[m]],max(depth[c]-lam*(depth[c]-bl),1e-6)) if m in use else None
  ch=[x for x in (walk(k_) for k_ in c.clades) if x is not None]
  if not ch:return None
  while len(ch)>1:
   (v1,l1),(v2,l2)=ch.pop(),ch.pop();C.append((v1-v2)/np.sqrt(l1+l2));L.append(l1+l2)
   ch.append(((v1/l1+v2/l2)/(1/l1+1/l2),l1*l2/(l1+l2)))
  v,l=ch[0];return v,l+lam*bl
 walk(t.root);return np.array(C),len(use),np.array(L)
trees=[here/x for x in ['china_bac120.tree','china_ar53.tree'] if (here/x).exists()]
def build(lam,cols=None):
 parts=[contrasts(x,lam,cols) for x in trees]
 return np.vstack([c for c,_,_ in parts]),sum(m for _,m,_ in parts),np.concatenate([l for _,_,l in parts])
# Pagel's lambda fitted to the preference contrasts by restricted likelihood (grid of 0.01)
def loglik(lam):
 c,_,l=build(lam,['pref']);u=c[:,0];return -0.5*(len(u)*np.log((u@u)/len(u))+np.log(l).sum())
grid=np.round(np.arange(0,1.0001,0.01),2);ll=[loglik(x) for x in grid];lam=float(grid[int(np.argmax(ll))])
c_,ns,_=build(lam);C=pd.DataFrame(c_,columns=traits.columns)
Z=C[['c','x','s']].to_numpy();H=Z@np.linalg.pinv(Z);R=lambda v:v-H@v
y=R(C.pref.to_numpy());S=rng.choice([-1.,1.],size=(NP,len(y)));Y=S*y
def W(cols):
 out={}
 for c in cols:
  x=pres.loc[ok.values,c].to_numpy(float)
  if x.sum()<5 or (1-x).sum()<5:continue
  cx=C[c].to_numpy()
  if (np.abs(cx)>0).sum()<10:continue
  rx=R(cx);out[c]=rx/(rx@rx)
 return out
Wm=W(f.index);Wc=W(f.control);rows=[];fam=[]
for name,sel in [('all',d!=0),('root_associated',d>0),('subsurface_associated',d<0)]:
 ms=[m for m in Wm if sel[m]];bo=[m for m in ms if f.control[m] in Wc]
 for mode,vec,keys in [('marker',lambda m:d[m]*Wm[m],ms),('control',lambda m:d[m]*Wc[f.control[m]],bo),('minus_control',lambda m:d[m]*(Wm[m]-Wc[f.control[m]]),bo)]:
  K=np.array([vec(m) for m in keys]);obs=K@y;null=Y@K.T
  rows.append(['families',name,mode,len(keys),int((obs>0).sum()),obs.mean(),(1+(null.mean(1)>=obs.mean()-1e-14).sum())/(NP+1)])
  if name=='all' and mode in('marker','control'):
   pf=(1+(null>=obs-1e-14).sum(0))/(NP+1)
   fam.append(pd.DataFrame({'contrast':mode,'family':keys,'signed_slope':obs,'sign_p':pf,'sign_q':false_discovery_control(pf)}))
cor=lambda u,v:float(u@v/np.sqrt((u@u)*(v@v)))
sm=R(C.score.to_numpy());sc=R(C.cscore.to_numpy())
for mode,u in [('marker',sm),('matched',sc)]:
 o=cor(u,y);nl=(Y@u)/np.sqrt((u@u)*(Y*Y).sum(1));rows.append(['genome_score','all',mode,len(y),0,o,(1+(nl>=o-1e-14).sum())/(NP+1)])
o=cor(sm,y)-cor(sc,y);nl=(Y@sm)/np.sqrt((sm@sm)*(Y*Y).sum(1))-(Y@sc)/np.sqrt((sc@sc)*(Y*Y).sum(1))
rows.append(['genome_score','all','marker_minus_matched',len(y),0,o,(1+(nl>=o-1e-14).sum())/(NP+1)])
rows.append(['species','all','in_trees',ns,0,np.nan,np.nan]);rows.append(['lambda','all','preference',0,0,lam,np.nan])
out=pd.DataFrame(rows,columns='analysis families contrast testable concordant value sign_p'.split())
out.to_csv(here/'phylo.tsv',sep='\t',index=False);fam=pd.concat(fam);fam.to_csv(here/'phylo_by_family.tsv',sep='\t',index=False)
print(out.to_string());print('markers q<.05',int(((fam.contrast=='marker')&(fam.sign_q<.05)).sum()),'matched q<.05',int(((fam.contrast=='control')&(fam.sign_q<.05)).sum()))
