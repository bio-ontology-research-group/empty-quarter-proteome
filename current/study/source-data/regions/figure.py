"""Reproduce the regional contributor figure from analyse.py outputs."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd,numpy as np
root=Path(__file__).resolve().parent
a=pd.read_table(root/'effects.tsv.gz').query('not filtered and not exact')
plt.rcParams.update({'pdf.fonttype':42,'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#718196','text.color':'#122f45','axes.labelcolor':'#122f45'})
blue='#2268ae';teal='#007967';pale='#bcd9ee';grey='#e1e4e6'
fig=plt.figure(figsize=(7.1,6.6))
fig.text(.01,.953,'a    Associations by number of leading species in common',weight='bold',size=11)
ax=fig.add_axes([.265,.633,.5,.221]);ax.spines['left'].set_visible(False)
for j,(lo,hi) in enumerate([(0,0),(1,3)]):
 for i,reg in enumerate(['west','middle']):
  z=a[(a.region==reg)&a.overlap.between(lo,hi)]
  n=len(z);m=sum(z.before>0);k=sum(z.recur)
  y=3-j*2.35-i
  for width,c in [(n,grey),(m,pale),(k,blue)]:ax.barh(y,width,.73,color=c)
  ax.text(-6,y,reg.title(),ha='right',va='center')
  ax.text(k/2,y,str(k),ha='center',va='center',color='white',weight='bold')
  ax.text(250,y,f'{m} agree, {n-m} differ',va='center')
 ax.text(-122,2.5-j*2.35,['None','At least one'][j],weight='bold',va='center')
ax.set(yticks=[],xlim=(0,240),xticks=[0,60,120,180,240],xlabel='Family–compartment associations')
from matplotlib.patches import Patch
fig.legend(handles=[Patch(color=c,label=t) for c,t in [(blue,'All three tests recur'),(pale,'Direction alone agrees'),(grey,'Direction changes')]],loc='upper center',bbox_to_anchor=(.5,.929),ncol=3,frameon=False)
fig.text(.01,.495,'b    Removing the largest local contributions to read share',weight='bold',size=11)
for i,(c0,c1,label,lab) in enumerate([('net','residual','Difference in mapped read share','Percentage points'),('before','after','Adjusted carrier preference','Log₁₀ abundance difference')]):
 ax=fig.add_axes([.095+i*.506,.115,.375,.275])
 ax.set_title(label,fontsize=9.4,pad=10,weight='bold')
 ax.axhline(0,color='#687989',lw=.8,ls='--')
 for j,(reg,color) in enumerate([('west',blue),('middle',teal)]):
  z=a[(a.region==reg)&(a.net>1e-10)&(a.residual<=1e-10)&(a.before>0)&a.after.notna()&(a.eligible==3)]
  xx=np.array([0,1])+j*2.15
  v=z[[c0,c1]].values
  ax.plot(xx,v.T,color=color,alpha=.27,lw=.75)
  ax.plot(xx,np.median(v,axis=0),color=color,lw=2.3,marker='o',ms=4)
  ax.text(xx.mean(),-.205,reg.title()+f'  (n = {len(z)})',transform=ax.get_xaxis_transform(),ha='center',color=color,weight='bold')
  print(reg,label,v.min(),v.max(),len(z))
 ax.set(xticks=[0,1,2.15,3.15],xticklabels=['Before','After']*2,xlim=(-.28,3.43),ylabel=lab)
 ax.margins(y=.1)
(root.parents[1]/'revision').mkdir(exist_ok=True)
fig.savefig(root.parents[1]/'revision'/'regional.pdf')
