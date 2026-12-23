"""Sensitivity of the comparison with matched families in Northwest China. The matched families were chosen in the
Rub' al-Khali catalogue (carrier count and protein length). Here every testable marker is paired again, among all
testable matched families of the same direction, with the family nearest in the number of Chinese carrier species,
(a) overall and (b) within the same main carrier phylum (ties in the main phylum go to the first name in alphabetical
order). The pairings one_to_one_* use every matched family once (assignment that minimises the summed absolute log
ratio of carrier counts; markers left without a matched family drop out). P values permute adjusted preferences among species within
taxonomic groups (9,999 permutations), as in species_permutation.py."""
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
rk=lambda t,k:[x for x in t.split(';') if len(x)>3 and x[0] in k]
g['stratum']=g.taxonomy.map(lambda t:rk(t,'dpcof')[-1]);g['phylum']=g.taxonomy.map(lambda t:(rk(t,'p') or rk(t,'d'))[0])
dirs=f.direction;rng=np.random.default_rng(20261226);NP=9999
b=a.div(a.sum(axis=1),axis=0);r=b.loc[p.run_root].to_numpy();k=b.loc[p.run_bulk].to_numpy();det=(r>0)|(k>0)
n=det.sum(0);ok=n>=10;pref=(np.where(det,np.log10(r+1e-6)-np.log10(k+1e-6),0.).sum(0)/np.maximum(n,1))[ok]
gg=g[ok];P=pres[ok];st=gg.stratum.to_numpy();ph=gg.phylum.to_numpy()
X=np.column_stack([pd.get_dummies(gg.stratum).to_numpy(float),gg.completeness,gg.contamination,np.log(gg.length/(gg.completeness/100))])
Q,_=np.linalg.qr(X);R=lambda v:v-Q@(Q.T@v)
def W(cols):
 out={}
 for c in cols:
  x=P[c].to_numpy(float)
  if x.sum()<5 or (1-x).sum()<5:continue
  v=pd.Series(x).groupby(st).agg(['min','max'])
  if (v['min']!=v['max']).sum()<3:continue
  rx=R(x);out[c]=(rx/(rx@rx),int(x.sum()),pd.Series(ph[x>0]).value_counts().rename_axis('p').reset_index(name='n').sort_values(['n','p'],ascending=[False,True]).p.iloc[0])
 return out
Wm=W(f.index);cdir={c:dirs[m] for m,c in f.control.items()};Wc=W(f.control);ry=R(pref)
idx=[np.flatnonzero(st==s) for s in np.unique(st)];Y=np.empty((NP,len(ry)))
for i in range(NP):
 y=ry.copy()
 for ix in idx:
  if len(ix)>1:y[ix]=ry[rng.permutation(ix)]
 Y[i]=y
rows=[];pairs=[]
for name,same_phylum in [('nearest_chinese_carrier_count',False),('nearest_count_same_main_phylum',True)]:
 for sel_name,sel in [('all',lambda d:True),('root_associated',lambda d:d>0),('subsurface_associated',lambda d:d<0)]:
  C=[];D=[];ratio=[]
  for m,(wm,nm,pm) in Wm.items():
   if not sel(dirs[m]):continue
   pool=[c for c,(wc,nc,pc) in Wc.items() if cdir[c]==dirs[m] and (pc==pm or not same_phylum)]
   if not pool:continue
   c=min(pool,key=lambda c:(abs(np.log(Wc[c][1]/nm)),c))
   C.append(dirs[m]*wm);D.append(dirs[m]*Wc[c][0]);ratio.append(Wc[c][1]/nm)
   if sel_name=='all':pairs.append([name,m,c,nm,Wc[c][1],pm])
  C=np.array(C);D=np.array(D);om=C@ry;oc=D@ry;diff=(C-D);obs=(diff@ry).mean();null=(Y@diff.T).mean(1)
  rows.append([name,sel_name,len(C),int((om>0).sum()),int((oc>0).sum()),om.mean(),oc.mean(),np.median(ratio),(1+(null>=obs-1e-14).sum())/(NP+1)])
from scipy.optimize import linear_sum_assignment
for name,same_phylum in [('one_to_one_chinese_carrier_count',False),('one_to_one_same_main_phylum',True)]:
 chosen={}
 for d in (1,-1):
  ms=sorted(m for m in Wm if dirs[m]==d);cs=sorted(c for c in Wc if cdir[c]==d)
  cost=np.array([[abs(np.log(Wc[c][1]/Wm[m][1]))+(1e6 if same_phylum and Wc[c][2]!=Wm[m][2] else 0) for c in cs] for m in ms])
  # costs rounded and a fixed small jitter added, so that equal costs give the same pairs on every machine
  jit=np.round(cost,6)+1e-9*np.random.default_rng(1).random(cost.shape)
  ri,ci=linear_sum_assignment(jit)
  chosen.update({ms[i]:cs[k] for i,k in zip(ri,ci) if cost[i,k]<1e5})
 for sel_name,sel in [('all',lambda d:True),('root_associated',lambda d:d>0),('subsurface_associated',lambda d:d<0)]:
  mm=[m for m in sorted(chosen) if sel(dirs[m])]
  C=np.array([dirs[m]*Wm[m][0] for m in mm]);D=np.array([dirs[m]*Wc[chosen[m]][0] for m in mm]);ratio=[Wc[chosen[m]][1]/Wm[m][1] for m in mm]
  if sel_name=='all':pairs+=[[name,m,chosen[m],Wm[m][1],Wc[chosen[m]][1],Wm[m][2]] for m in mm]
  om=C@ry;oc=D@ry;diff=(C-D);obs=(diff@ry).mean();null=(Y@diff.T).mean(1)
  rows.append([name,sel_name,len(C),int((om>0).sum()),int((oc>0).sum()),om.mean(),oc.mean(),np.median(ratio),(1+(null>=obs-1e-14).sum())/(NP+1)])
tc=pd.Series({c:v[1] for c,v in Wc.items()});tm=pd.Series({m:v[1] for m,v in Wm.items()})
rows.append(['carriers_in_china','median_markers_matched_all',len(tm),len(tc),0,tm.median(),tc.median(),tc.median()/tm.median(),np.nan])
out=pd.DataFrame(rows,columns='pairing families pairs marker_concordant matched_concordant marker_mean_slope matched_mean_slope median_carrier_ratio marker_minus_matched_p'.split())
out.to_csv(here/'controls.tsv',sep='\t',index=False);pd.DataFrame(pairs,columns='pairing marker matched marker_carriers matched_carriers main_phylum'.split()).to_csv(here/'controls_pairs.tsv',sep='\t',index=False)
print(out.to_string())
