"""Reproduce the carrier contributions in Figure 5b from site means."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
t=np.genfromtxt(root/'site-differences.tsv',names=True,delimiter='\t')
assert len(t)==41 and len(set(t['site']))==41
for k in ['D','C']:
 assert np.allclose(t[k],t['L']+t['other']+t[k+'only'])
ind=np.random.default_rng(20261216).integers(len(t),size=(10000,len(t)))
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
fig=plt.figure(figsize=(7.1,8.0))
ax=fig.add_axes([.389,.294,.403,.183])
fig.text(.02,.538,'b    Shallow subsurface minus root-adjacent soil',weight='bold',size=10.4)
flt=pd.read_table(root/'adjusted.tsv').query('threshold==1').set_index('group')
fig.text(.805,.489,'All',ha='left',size=9,weight='bold')
fig.text(.887,.489,'Filtered',ha='left',size=9,weight='bold')
ax.axvline(0,color='#688293',ls=':',lw=1)
with open(root/'carrier-means.tsv','w') as f:
 print('Group','Mean','Lower','Upper',sep='\t',file=f)
 for y,(k,label) in zip([5.6,4.6,3,2,1,0],[('D','All DUF1529 (47)'),('C','All ChrB C-terminal (159)'),('L','Ordered pair (27)'),('other','Other shared (7)'),('Donly','DUF1529 alone (13)'),('Conly','ChrB C-terminal alone (125)')]):
  m=t[k].mean()
  l,h=np.quantile(t[k][ind].mean(1),[.025,.975])
  print(label,m,l,h,sep='\t',file=f)
  c='#2a78d6' if y>4 else '#118862' if k=='L' else '#455f71'
  row=flt.loc[k]
  u=row['mean']
  ax.errorbar(u,y-.165,xerr=[[u-row.low],[row.high-u]],fmt='o',ms=3,mfc='white',color='#eb6834',elinewidth=1,capsize=1.5)
  ax.text(1.235,y,f'{u:.2f}'.replace('-0.00','0.00').replace('-','−'),va='center',transform=ax.get_yaxis_transform(),size=9,color='#b64210')
  ax.errorbar(m,y+.165,xerr=[[m-l],[h-m]],fmt='o' if y<4 else 'D',ms=4,color=c,elinewidth=1.5,capsize=2)
  ax.text(-.04,y,label[:-1]+"/"+str(int(row.n))+")",ha='right',va='center',transform=ax.get_yaxis_transform(),size=9,color=c)
  ax.text(1.035,y,f'{m:.2f}'.replace('-','−'),va='center',transform=ax.get_yaxis_transform(),size=9,color=c)
ax.axhline(3.84,xmin=-.65,xmax=1.15,lw=.6,color='#b5c5ce',clip_on=False)
ax.set(xlim=(-.55,6.65),ylim=(-.6,6.2),yticks=[],xticks=[0,2,4,6],xlabel='Difference in read share (percentage points)')
ax.tick_params(labelsize=9)

import pandas as pd
from matplotlib.patches import Polygon
blue,teal,orange='#2a78d6','#118862','#eb6834'
fig.text(.02,.965,'a    Carrier read shares before and after scaling by extract DNA',weight='bold',size=10.4)
dna=pd.read_table(root/'paired.tsv').sort_values(['contrast','share'],ascending=[False,True])
names={'M90':'DUF1529','M11':'ChrB C-terminal','M108':'Fasciclin','M15':'Isochorismatase','M131':'NTPase I-T','M08':'Cupin','M66':'FAD binding','M50':'ACR transporter','M76':'Flavoprotein','M93':'Pyridine redox','M43':'MFS transporter','M73':'PQQ binding'}
a=fig.add_axes([.389,.635,.55,.293])
a.set(xlim=(-2.2,6.6),ylim=(-.7,14.4),yticks=[],xlabel='Median log$_2$ ratio of root-adjacent to bare soil')
a.axvline(0,color='#688293',ls=':',lw=1)
a.axhline(8.85,xmin=-.65,color='#c4d2d8',clip_on=False,lw=.6)
for i,r in enumerate(dna.itertuples()):
 y=13-i+(.65 if i<5 else 0)
 tag=r.id in ['M90','M11'] or (r.id=='M108' and r.contrast=='RD')
 a.text(-.032,y,names[r.id]+'  '+r.id+('*' if r.id=='M93' else ''),transform=a.get_yaxis_transform(),ha='right',va='center',color=teal if tag else blue,size=8.5,weight='bold' if tag else 'normal')
 a.plot([min(r.share,r.mapped),r.scaled],[y,y],color='#a9bdc9',lw=1)
 a.plot(r.mapped,y,'|',ms=7,mew=1.6,color='black',zorder=4,label='Mapped' if not i else None)
 a.plot(r.share,y,'o',color=blue,ms=4,label='Total' if not i else None)
 a.plot(r.scaled,y,'D',color=orange,ms=4,label='Total × DNA concentration' if not i else None)
assert dna.contrast.tolist()==['RS']*5+['RD']*9 and dna.scaled.max()<6.6
for y,name in [(11.6,'Surface'),(4,'Subsurface')]:
 a.text(-.652,y,name,transform=a.get_yaxis_transform(),va='center',ha='center',rotation=90,size=9,color=blue)
a.legend(loc='lower center',bbox_to_anchor=(.27,-.294),frameon=False,ncol=3,fontsize=9)
fig.text(.02,.204,'c    Genes on the same strand in transcriptional order',weight='bold',size=10.4)
ax=fig.add_axes([.054,.015,.92,.17]);ax.axis('off')
for row,(genes,n) in enumerate([(['Cytochrome c','DUF305','COG3544'],'28 of 32 cytochrome loci'),(['MxxHH 56/56','Lipobox 37/56'],'56 pairs in total'),(['DUF1529','ChrB C-term.'],'28 pairs within four positions'),(['DGPF / YciI','ECF42-like'],'39 of 52 YciI copies')]):
 y=.875-row*.25
 for j,label in enumerate(genes):
  x=(j+int(row==1))*(.34 if row==2 else .204)
  if row!=1:ax.add_patch(Polygon([(x,y-.076),(x+.172,y-.076),(x+.172,y-.104),(x+.198,y),(x+.172,y+.104),(x+.172,y+.076),(x,y+.076)],color=teal if label in ['COG3544','ECF42-like','Lipobox 37/56','ChrB C-term.'] else blue))
  ax.text(x+.09,y,label,color=(blue if row==1 else 'white'),ha='center',va='center',size=8.5)
 if row==2:ax.text(.265,y,'⋯',ha='center',va='center',size=11)
 ax.text(.63,y,n,va='center',size=8.5)
(root.parent/'revision').mkdir(parents=True,exist_ok=True)
fig.savefig(root.parent/'revision/carrier-means.pdf')
