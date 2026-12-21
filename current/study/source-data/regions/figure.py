"""Reproduce the regional contributor figure from derived associations."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
root=Path(__file__).resolve().parent
def read(n):return pd.read_table(root/n)
d=read('disjoint.tsv').query('hit')
t=read('transfer.tsv')
m=read('matched.tsv')
plt.rcParams.update({'pdf.fonttype':42,'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#718196','text.color':'#122f45','axes.labelcolor':'#122f45'})
blue='#2268ae';teal='#007967';grey='#617286';orange='#b84e19'
fig=plt.figure(figsize=(7.1,7.6))
fig.text(.01,.96,'a    Which carriers qualified both inside and outside each region?',weight='bold',size=11)
a=fig.add_axes([.225,.756,.70,.143])
for i,r in enumerate(['west','middle']):
 q=d[(d.region==r)&(d.overlap==0)]
 x=100*q.shared/q.eligible
 a.scatter(x,1-i+np.random.default_rng(i).uniform(-.22,.22,len(q)),color=blue,s=6,alpha=.32,lw=0)
 a.plot([x.median()]*2,[1-i-.27,1-i+.27],color=orange,lw=2)
 a.text(103,1-i,f'{x.median():.1f}%',va='center',color=orange)
a.set(xlim=(0,100),ylim=(-.5,1.5),yticks=[0,1],yticklabels=['Middle (239)','West (239)'],xlabel='Eligible carriers shared with other regions (%)')
fig.text(.01,.638,'b    Western associations after excluding shared species',weight='bold',size=11)
fig.text(.024,.598,'Root comparison',weight='bold')
fig.text(.355,.598,'Median difference in preference',weight='bold')
fig.text(.815,.598,'Same direction',weight='bold')
b=fig.add_axes([.35,.372,.42,.202])
b.axvline(0,color='#9cabb8',lw=.8)
for i,x in enumerate(m.query('statistic=="median"').itertuples()):
 y=3-i
 z=m[(m.key==x.key)&(m.exclusion==x.exclusion)&(m.statistic=='count')].iloc[0]
 b.plot([x.low,x.high],[y,y],color=grey,lw=1.5)
 b.scatter(x.median,y,marker='|',s=75,color=grey)
 b.scatter(x.observed,y,s=45,color=teal,zorder=3)
 b.text(-.78,y,('Surface' if x.key=='RS' else 'Subsurface')+('' if i%2==0 else ' + genus filter'),transform=b.get_yaxis_transform(),va='center')
 b.text(1.20,y,f'{int(z.observed)} / {x.n}',transform=b.get_yaxis_transform(),va='center')
b.set(xlim=(-.23,.43),ylim=(-.5,3.5),yticks=[],xlabel='Signed difference (log$_{10}$ scale)')
b.spines['left'].set_visible(False)
fig.text(.05,.286,'●   Observed median',color=teal)
fig.text(.40,.286,'—   Central 95% of matched draws, with median',color=grey)
fig.text(.01,.232,'c    Western associations with an estimable comparison family',weight='bold',size=11)
c=fig.add_axes([.26,.083,.69,.113])
v=t.pivot(index=['region','key','discovery'],columns='hit',values='species').dropna().sort_values(True)
for i,(_,r) in enumerate(v.iterrows()):
 c.plot([r[False],r[True]],[0,1],lw=.95,color='#96aac1')
for i,col in enumerate([False,True]):
 c.scatter(v[col],np.full(len(v),i),s=16,color=blue,zorder=3)
 c.scatter(v[col].median(),i,marker='D',color=orange,s=32,zorder=4)
c.axvline(0,lw=.8,color=grey,ls='--')
c.set(ylim=(-.35,1.35),yticks=[0,1],yticklabels=['Comparison (17)','Three tests (17)'],xlabel='Signed difference (log$_{10}$ scale)')
(root.parents[1]/'revision').mkdir(exist_ok=True)
fig.savefig(root.parents[1]/'revision'/'regional.pdf')
