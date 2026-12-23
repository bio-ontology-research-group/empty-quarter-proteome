"""Scope of the transfer to Northwest China. (a) Families tested one by one with centring within genera of the common
classification. (b) The genome score by genus status and by phylum. (c) The two components of preference: detection
(share of locations with the species in the rhizosphere alone minus the share with it in bulk soil alone) and abundance
where both samples contain the species. (d) Agreement by COG category. Run after macros.py has written
SupplementaryData7.tsv."""
import pandas as pd,numpy as np
from pathlib import Path
from scipy.stats import false_discovery_control,fisher_exact
here=Path(__file__).resolve().parent
p=pd.read_table(here/'candidate_pairs.tsv').set_index('block')
e=pd.read_table(here/'exclusions.tsv').set_index('genome')
f=pd.read_table(here/'families.tsv').set_index('family')
g=pd.read_table(here/'genomes.tsv').set_index('genome').loc[e.index]
a=pd.read_table(here/'depth.tsv.gz',index_col=0)[e.index]
z=pd.read_table(here/'presence.tsv.gz',header=None)
pres=pd.crosstab(z[0],z[1]).reindex(index=e.index,columns=list(f.index)+list(f.control),fill_value=0).clip(upper=1)
rank=lambda t,k:[x for x in t.split(';') if len(x)>3 and x[0] in k]
t232=pd.read_table(here/'taxonomy_r232.tsv').set_index('genome').classification.reindex(g.index)
g['stratum']=t232.map(lambda t:rank(t,'dpcof')[-1]);g['genus']=t232.map(lambda t:(rank(t,'g') or [''])[0]);g['phylum']=t232.map(lambda t:rank(t,'p')[0])
eq=set(open(here/'eq_genera_r232.txt').read().split())
g['status']=np.where(g.genus=='','no genus assigned',np.where(g.genus.isin(eq),'genus shared with the Rub\' al-Khali','genus absent from the Rub\' al-Khali'))
d=f.direction;NP=9999
b=a.div(a.sum(axis=1),axis=0);r=b.loc[p.run_root].to_numpy();k=b.loc[p.run_bulk].to_numpy()
det=(r>0)|(k>0);both=(r>0)&(k>0);n=det.sum(0);ok=n>=10
pref=(np.where(det,np.log10(r+1e-6)-np.log10(k+1e-6),0.).sum(0)/np.maximum(n,1))
detdiff=(((r>0)&(k==0)).sum(0)-((k>0)&(r==0)).sum(0))/np.maximum(n,1)
nb=both.sum(0);abund=np.where(both,np.log10(np.where(both,r,1))-np.log10(np.where(both,k,1)),0.).sum(0)/np.maximum(nb,1)
def setup(mask,group):
 gg=g[mask];X=np.column_stack([pd.get_dummies(gg[group]).to_numpy(float),gg.completeness,gg.contamination,np.log(gg.length/(gg.completeness/100))])
 Q,_=np.linalg.qr(X);R=lambda v:v-Q@(Q.T@v);st=gg[group].to_numpy();idx=[np.flatnonzero(st==s) for s in np.unique(st)]
 def perm(ry,rng):
  Y=np.empty((NP,len(ry)))
  for i in range(NP):
   y=ry.copy()
   for ix in idx:
    if len(ix)>1:y[ix]=ry[rng.permutation(ix)]
   Y[i]=y
  return Y
 return gg,R,st,perm
score=lambda P:P[f.index].to_numpy(float)@d.to_numpy()
cscore=lambda P:P[f.control].to_numpy(float)@d.to_numpy()
rows=[]
# (a) one family at a time, within genera
mask=ok&(g.genus!='').values;gg,R,st,perm=setup(mask,'genus');P=pres[mask];ry=R(pref[mask]);Y=perm(ry,np.random.default_rng(20261225));fam=[]
for kind,cols in [('marker',f.index),('control',f.control)]:
 for m,c in zip(f.index,cols):
  x=P[c].to_numpy(float)
  if x.sum()<5 or (1-x).sum()<5:continue
  v=pd.Series(x).groupby(st).agg(['min','max'])
  if (v['min']!=v['max']).sum()<3:continue
  w=d[m]*R(x)/(R(x)@R(x));o=w@ry;fam.append([kind,m,o,(1+((Y@w)>=o-1e-14).sum())/(NP+1)])
fam=pd.DataFrame(fam,columns='contrast family signed_slope permutation_p'.split())
fam=fam[(fam.contrast=='marker')|fam.family.isin(fam.family[fam.contrast=='marker'])]
fam['permutation_q']=fam.groupby('contrast').permutation_p.transform(false_discovery_control)
fam.to_csv(here/'scope_within_genera_by_family.tsv',sep='\t',index=False)
# (b) genome score by genus status and phylum, centred within taxonomic families
def cor(mask,group,lab,what):
 gg,R,st,perm=setup(mask,group);P=pres[mask];ry=R(pref[mask]);Y=perm(ry,np.random.default_rng(20261226));ny=np.linalg.norm(ry)
 u=lambda v:R(v)/np.linalg.norm(R(v));um,uc=u(score(P)),u(cscore(P))
 pv=lambda w:(1+((Y@w)/ny>=(w@ry)/ny-1e-14).sum())/(NP+1)
 rows.append([what,lab,int(mask.sum()),um@ry/ny,pv(um),uc@ry/ny,pv(um-uc)])
for s in pd.unique(g.status):cor(ok&(g.status==s).values,'stratum',s,'genus status')
for ph,c in g.phylum[ok].value_counts().items():
 if c>=15:cor(ok&(g.phylum==ph).values,'stratum',ph[3:],'phylum')
pd.DataFrame(rows,columns='grouping group species marker_r marker_p matched_r marker_minus_matched_p'.split()).to_csv(here/'scope_score.tsv',sep='\t',index=False)
# (c) detection and abundance
out=[]
def comp(mask,y,lab):
 gg,R,st,perm=setup(mask,'stratum');P=pres[mask];ry=R(y[mask]);rs=R(score(P));Y=perm(ry,np.random.default_rng(20261227))
 w=rs/np.linalg.norm(rs);ny=np.linalg.norm(ry);lo,hi=np.quantile(rs,[1/3,2/3]);eff=ry[rs>=hi].mean()-ry[rs<=lo].mean()
 rc=R(cscore(P));wc=rc/np.linalg.norm(rc)
 out.append([lab,int(mask.sum()),w@ry/ny,(1+((Y@w)/ny>=w@ry/ny-1e-14).sum())/(NP+1),wc@ry/ny,eff,(1+((Y[:,rs>=hi].mean(1)-Y[:,rs<=lo].mean(1))>=eff-1e-14).sum())/(NP+1)])
comp(ok,pref,'preference (log10, detection in either sample)')
comp(ok,detdiff,'detection difference (share of locations)')
comp(nb>=5,abund,'abundance ratio, both samples, five locations (log10)')
comp(nb>=10,abund,'abundance ratio, both samples, ten locations (log10)')
o=pd.DataFrame(out,columns='quantity species marker_r marker_p matched_r upper_minus_lower_third third_p'.split())
o.loc[len(o)]=['correlation of preference with detection difference',int(ok.sum()),np.corrcoef(pref[ok],detdiff[ok])[0,1],np.nan,np.nan,np.nan,np.nan]
o.loc[len(o)]=['median share of informative locations with one sample detected',int(ok.sum()),float(np.median(1-nb[ok]/n[ok])),np.nan,np.nan,np.nan,np.nan]
o.to_csv(here/'scope_components.tsv',sep='\t',index=False)
# (d) agreement by COG category; a family with several letters counts in each
s7=pd.read_table(here/'SupplementaryData7.tsv');s7=s7[s7.species_signed_slope.notna()];cat=[]
for dr,lab in [(-1,'subsurface-associated'),(1,'root-associated')]:
 x=s7[s7.direction==dr];ag=x.species_signed_slope>0
 for c in sorted(set(''.join(x.cog.dropna()))-set('-')):
  inn=x.cog.fillna('').str.contains(c)
  if inn.sum()<5:continue
  tab=[[int((ag&inn).sum()),int((~ag&inn).sum())],[int((ag&~inn).sum()),int((~ag&~inn).sum())]]
  cat.append([lab,c,int(inn.sum()),tab[0][0],x.species_signed_slope[inn].mean(),fisher_exact(tab,alternative='greater')[1],len(x),int(ag.sum())])
pd.DataFrame(cat,columns='direction cog_category families agree mean_signed_slope fisher_p families_in_direction agree_in_direction'.split()).to_csv(here/'scope_categories.tsv',sep='\t',index=False)
if __name__=='__main__':
 for fn in ['scope_score.tsv','scope_components.tsv','scope_categories.tsv']:print(pd.read_table(here/fn).round(4).to_string(index=False))
 m=fam[fam.contrast=='marker'];c=fam[fam.contrast=='control'];print('within genera: markers',len(m),'agree',int((m.signed_slope>0).sum()),'q<.05',int((m.permutation_q<.05).sum()),'controls',len(c),int((c.permutation_q<.05).sum()))
 old=pd.read_table(here/'species_permutation_by_family.tsv').query('contrast=="marker" and permutation_q<.05').family
 print(m[m.family.isin(old)].merge(s7[['family','pfam']],on='family')[['pfam','signed_slope','permutation_p','permutation_q']].to_string(index=False),len(set(old)-set(m.family)),'untestable')
 print(s7[s7.desc.fillna('').str.contains('asciclin')|s7.pfam.fillna('').str.contains('asciclin')][['direction','pfam','species_signed_slope','species_permutation_p']].to_string())
