"""Comparison among related species in Northwest China, added after the planned analysis (descriptive).
Species preference: mean over locations of the difference in log10(share+1e-6) between rhizosphere and bulk soil,
at locations with detection in either sample. Presence and preference are centred within taxonomic families
(next assigned rank when the family is unnamed) and adjusted for completeness, contamination and log estimated size,
as in the first test of the Rub' al-Khali screen. Sign assignment to one-degree cells gives the null."""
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
ani=pd.read_table(here/'ani.tsv');e['no_hit']=~e.index.isin(set(ani.Query_file.map(lambda x:Path(x).stem)))
def stratum(t):
 r=[x for x in t.split(';') if len(x)>3 and x[0] in 'dpcof']
 return r[-1]
g['stratum']=g.taxonomy.map(stratum)
xy=np.array([list(map(float,x.split('_'))) for x in p.index])
cells=pd.factorize(pd.Series(['_'.join(map(str,r)) for r in np.floor(xy)]))[0]
rng=np.random.default_rng(20261223)
signs=rng.choice([-1.,1.],(99999,cells.max()+1))[:,cells]
rows=[];fam=[]
for what,mask in [('full',np.ones(len(e),bool)),('no_ani95',e.no_detected_match.values),('no_detected_similarity',e.no_hit.values)]:
 for minsites in [10,5]:
  b=a.loc[:,mask];b=b.div(b.sum(axis=1),axis=0)
  r=b.loc[p.run_root].to_numpy();k=b.loc[p.run_bulk].to_numpy()
  det=(r>0)|(k>0);D=np.where(det,np.log10(r+1e-6)-np.log10(k+1e-6),0.);n=det.sum(0)
  ok=n>=minsites;D=D[:,ok]/n[ok];gg=g.loc[mask][ok];P=pres.loc[mask][ok]
  size=np.log(gg.length/(gg.completeness/100))
  X=np.column_stack([pd.get_dummies(gg.stratum).to_numpy(float),gg.completeness,gg.contamination,size])
  Q,_=np.linalg.qr(X);R=lambda v:v-Q@(Q.T@v)
  strata=gg.stratum.to_numpy()
  def weights(cols):
   W={}
   for c in cols:
    x=P[c].to_numpy(float)
    if x.sum()<5 or (1-x).sum()<5:continue
    v=pd.Series(x).groupby(strata).agg(['min','max']);
    if (v['min']!=v['max']).sum()<3:continue
    rx=R(x);W[c]=R(rx)/(rx@rx)          # slope of adjusted preference on adjusted presence
   return W
  Wm=weights(f.index);Wc=weights(f.control)
  dirs=f.direction
  for name,sel in [('all',dirs!=0),('root_associated',dirs>0),('subsurface_associated',dirs<0)]:
   ms=[m for m in Wm if sel[m]]
   both=[m for m in ms if f.control[m] in Wc]
   for mode,vec,keys in [('marker',lambda m:dirs[m]*Wm[m],ms),('control',lambda m:dirs[m]*Wc[f.control[m]],both),('minus_control',lambda m:dirs[m]*(Wm[m]-Wc[f.control[m]]),both)]:
    if not keys:continue
    C=np.array([vec(m) for m in keys])
    per=C@D.sum(0)                      # signed slope per family
    loc=D@C.mean(0)                     # contribution of each location to the mean slope
    stat=loc.sum();null=signs@loc
    rows.append([what,minsites,int(ok.sum()),name,mode,len(keys),int((per>0).sum()),per.mean(),np.median(per),(1+(null>=stat-1e-14).sum())/100000])
    if mode in('marker','control') and name=='all':fam+= [[what,minsites,mode,m,dirs[m],s] for m,s in zip(keys,per)]
out=pd.DataFrame(rows,columns='genomes min_locations species families contrast testable concordant mean_slope median_slope one_sided_p'.split())
out.to_csv(here/'species_test.tsv',sep='\t',index=False)
pd.DataFrame(fam,columns='genomes min_locations contrast family direction signed_slope'.split()).to_csv(here/'species_test_families.tsv',sep='\t',index=False)

# ---- per-family probabilities, priorities, annotation groups, batch retention, mapping and carrier overlap
q=pd.read_table(here/'eq_markers.tsv').set_index('family')
t=pd.read_table(here/'family_results.tsv').set_index('family')
mask=np.ones(len(e),bool);b=a.div(a.sum(axis=1),axis=0)
r=b.loc[p.run_root].to_numpy();k=b.loc[p.run_bulk].to_numpy();det=(r>0)|(k>0)
D=np.where(det,np.log10(r+1e-6)-np.log10(k+1e-6),0.);n=det.sum(0);ok=n>=10;D=D[:,ok]/n[ok];gg=g[ok];P=pres[ok]
X=np.column_stack([pd.get_dummies(gg.stratum).to_numpy(float),gg.completeness,gg.contamination,np.log(gg.length/(gg.completeness/100))])
Q,_=np.linalg.qr(X);R=lambda v:v-Q@(Q.T@v);strata=gg.stratum.to_numpy();rec=[]
for m in f.index:
 x=P[m].to_numpy(float)
 if x.sum()<5 or (1-x).sum()<5:continue
 v=pd.Series(x).groupby(strata).agg(['min','max'])
 if (v['min']!=v['max']).sum()<3:continue
 rx=R(x);w=f.direction[m]*R(rx)/(rx@rx);loc=D@w
 rec.append([m,f.direction[m],int(x.sum()),loc.sum(),(1+((signs@loc)>=loc.sum()-1e-14).sum())/100000])
s=pd.DataFrame(rec,columns='family direction carriers signed_slope one_sided_p'.split()).set_index('family')
s=s.join(q[['cls','cog','desc','pfam','n_members_with_function','batch_retained_RD','priority_RD']])
from scipy.stats import false_discovery_control
s['q']=false_discovery_control(s.one_sided_p.to_numpy())
s.to_csv(here/'species_test_by_family.tsv',sep='\t')
S={'testable':len(s),'concordant':int((s.signed_slope>0).sum()),'q05':int(((s.q<.05)&(s.signed_slope>0)).sum()),'p05':int(((s.one_sided_p<.05)).sum())}
for lab,sub in [('retained',s[s.batch_retained_RD==True]),('unretained',s[s.batch_retained_RD!=True]),('unassigned',s[s.cls!='known function']),('priority',s[s.priority_RD==True])]:
 S[lab+'_n']=len(sub);S[lab+'_pos']=int((sub.signed_slope>0).sum())
print(S);print(s[s.priority_RD==True][['direction','desc','carriers','signed_slope','one_sided_p']].to_string())
c=s.assign(c=s.cog.fillna('-').str[0]).groupby(['c']).signed_slope.agg(n='size',pos=lambda x:(x>0).sum()).sort_values('n',ascending=False);print(c.head(12).T.to_string())
print(s.sort_values('one_sided_p').head(25)[['direction','desc','cog','carriers','signed_slope','one_sided_p','q']].to_string())
mp=pd.read_table(here/'mapping.tsv').set_index('run');sh=100*mp.retained_reads/mp.primary_reads
S['map_root']=round(sh[p.run_root].median(),1);S['map_bulk']=round(sh[p.run_bulk].median(),1);S['map_min']=round(sh[list(p.run_root)+list(p.run_bulk)].min(),1);S['map_max']=round(sh[list(p.run_root)+list(p.run_bulk)].max(),1)
# carrier overlap among testable families (Jaccard >= 0.3 among eligible species)
M=P[s.index].to_numpy(bool).T;inter=(M[:,None,:]&M[None,:,:]).sum(2);uni=(M[:,None,:]|M[None,:,:]).sum(2);J=inter/np.maximum(uni,1)
from scipy.sparse.csgraph import connected_components
nc,lab=connected_components(J>=.3);S['components']=int(nc);S['largest_component']=int(np.bincount(lab).max())
comp=pd.Series(lab,index=s.index);cm=s.signed_slope.groupby(comp).mean();S['components_concordant']=int((cm>0).sum())
S['species']=int(ok.sum());S['strata']=int(gg.stratum.nunique())
pd.Series(S).to_csv(here/'species_test_summary.tsv',sep='\t',header=False);print(S)
