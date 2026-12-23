"""Figure 4: habitat associations from the Rub' al-Khali among related species in Northwest China. Run after species_test.py, followup.py and prediction.py."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
here=Path(__file__).resolve().parent
t=pd.read_table(here/'species_test_families.tsv').query('genomes=="full" and min_locations==10')
sp=pd.read_table(here/'species_test.tsv').query('min_locations==10 and families=="all"').set_index(['genomes','contrast'])
o=pd.read_table(here/'followup.tsv').query('families=="all"').set_index(['genomes','contrast'])
plt.rcParams.update({'pdf.fonttype':42,'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#718196','text.color':'#122f45','axes.labelcolor':'#122f45','xtick.color':'#122f45','ytick.color':'#122f45'})
blue='#2268ae';teal='#007967';grey='#617286';orange='#b84e19'
fig=plt.figure(figsize=(7.1,6.6))
fig.text(.01,.965,'a    Carriers compared with related species in Northwest China',weight='bold',size=11)
a=fig.add_axes([.30,.60,.44,.31])
def sel(c,d):return t[(t.contrast==c)&(np.sign(t.direction)==d)].signed_slope
groups=[('Root-associated families',sel('marker',1),teal),('Their matched families',sel('control',1),grey),('Subsurface-associated families',sel('marker',-1),blue),('Their matched families',sel('control',-1),grey)]
rng=np.random.default_rng(1)
for i,(lab,v,c) in enumerate(groups):
 y=3-i
 a.scatter(v.clip(-2.4,2.4),y+rng.uniform(-.28,.28,len(v)),s=8,color=c,alpha=.5,lw=0)
 a.plot([v.median()]*2,[y-.34,y+.34],color=orange,lw=2)
 a.text(-.67,y,lab,transform=a.get_yaxis_transform(),va='center')
 a.text(1.04,y,f'{int((v>0).sum())} / {len(v)}',transform=a.get_yaxis_transform(),va='center')
a.axvline(0,color='#9cabb8',lw=.8)
a.set(ylim=(-.6,3.6),yticks=[],xlim=(-2.5,2.5),xlabel='Carrier difference in the predicted direction (log$_{10}$ scale)')
a.spines['left'].set_visible(False)
fig.text(.76,.925,'Same direction',weight='bold')
fig.text(.01,.47,'b    Families in the predicted direction',weight='bold',size=11)
b=fig.add_axes([.30,.12,.44,.30])
rows=[('Related species, all genomes',sp.loc[('full','marker')],sp.loc[('full','control')],'testable'),('Without shared species',sp.loc[('no_ani95','marker')],sp.loc[('no_ani95','control')],'testable'),('No nucleotide similarity',sp.loc[('no_detected_similarity','marker')],sp.loc[('no_detected_similarity','control')],'testable'),('Summed carrier abundance\n(planned statistic)',o.loc[('full','marker')],o.loc[('full','control')],'eligible')]
for i,(lab,m,c,nk) in enumerate(rows):
 y=3-i;pm=100*m.concordant/m[nk];pc=100*c.concordant/c[nk]
 b.plot([pc,pm],[y,y],color='#9cabb8',lw=1.2,zorder=1)
 b.scatter(pc,y,s=42,facecolor='white',edgecolor=grey,lw=1.4,zorder=2);b.scatter(pm,y,s=46,color=teal,zorder=3)
 b.text(-.67,y,lab,transform=b.get_yaxis_transform(),va='center')
 b.text(1.04,y,f'{int(m.concordant)} / {int(m[nk])}',transform=b.get_yaxis_transform(),va='center',color=teal)
 b.text(1.27,y,f'{int(c.concordant)} / {int(c[nk])}',transform=b.get_yaxis_transform(),va='center',color=grey)
b.axvline(50,color='#9cabb8',lw=.8,ls='--')
b.set(xlim=(40,80),ylim=(-.6,3.6),yticks=[],xlabel='Families in the predicted direction (%)')
b.spines['left'].set_visible(False)
fig.text(.76,.435,'Markers',weight='bold',color=teal);fig.text(.86,.435,'Matched',weight='bold',color=grey)
# panel c: marker gene content of each species against its preference
k=6.6/9.7;fig.set_size_inches(7.1,9.7)
for ax in fig.axes:
 x0,y0,w,h=ax.get_position().bounds;ax.set_position([x0,1-k+y0*k,w,h*k])
for tx in fig.texts:tx.set_y(1-k+tx.get_position()[1]*k)
ps=pd.read_table(here/'prediction_species.tsv');pr=pd.read_table(here/'prediction.tsv').query('genomes=="full"').set_index('quantity')
fig.text(.01,.285,'c    Marker families in a genome and preference of its species',weight='bold',size=11)
for j,(col,lab,c,key) in enumerate([('adjusted_score','Markers',teal,'marker'),('adjusted_matched_score','Matched families',grey,'matched')]):
 ax=fig.add_axes([.10+.47*j,.06,.37,.19])
 x=ps[col];y=ps.adjusted_preference
 ax.scatter(x.clip(-12,12),y.clip(-2,2),s=6,color=c,alpha=.35,lw=0)
 q=pd.qcut(x,5,duplicates='drop');m=ps.groupby(q,observed=True).agg(x=(col,'mean'),y=('adjusted_preference','mean'),se=('adjusted_preference','sem'))
 ax.errorbar(m.x,m.y,yerr=1.96*m.se,color=orange,marker='o',ms=4,lw=1.5)
 ax.axhline(0,color='#9cabb8',lw=.8)
 ax.set(xlim=(-12.5,12.5),ylim=(-2.1,2.1),xlabel='Root-associated minus subsurface-associated\n'+('markers' if j==0 else 'matched families')+' carried (adjusted)')
 if j==0:ax.set_ylabel('Rhizosphere preference\n(adjusted, log$_{10}$)')
 ax.set_title(f'{lab}: $r$ = {pr.value[key]:.2f}',loc='left',size=9,color=c,weight='bold')
fig.savefig(here.parent.parent/'revision'/'external.pdf');fig.savefig(here/'external.png',dpi=130)
