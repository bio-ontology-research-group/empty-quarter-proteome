"""Replot the genome comparison for the soil subset and catalogue-wide family controls."""
from pathlib import Path
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
o=Path(__file__).parent
def read(n):return pd.read_table(o/n)
x=read('inputs/per_genome_reconciliation.tsv')
x['group']=np.select([x.gtdb_classification.str.contains('p__Thermoplasmatota'),x.gtdb_classification.str.startswith('d__Archaea')],['Thermoplasmatota','Other archaea'],'Bacteria')
original=read('../sorting_draft/results/credibility_panels/panel_fig2a.tsv')
for t in original.itertuples():
 g=x[x.group==t.taxon_group]
 assert len(g)==t.n_genomes
 np.testing.assert_allclose(100*g[['dark_fraction','complete_ge100_dark_fraction']].median(),[t.all_dark_median_pct,t.comp100_dark_median_pct])
x=x[~x.genome.isin((o.parent/'sorting_draft/inputs/excluded_genomes.txt').read_text().split())]
assert len(x)==5437
plt.rcParams.update({'font.size':8,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig,axes=plt.subplots(2,2,figsize=(8.6,5.9),layout='constrained')
a,b,c,d=axes.ravel()
teal,orange,grey='#148775','#dd6328','#7f8790'
labels=[]
for j,group in enumerate(original.taxon_group):
 g=x[x.group==group]
 labels.append(f'{group}\n(n={len(g):,})')
 for k,(col,color) in enumerate([('dark_fraction',teal),('complete_ge100_dark_fraction',orange)]):
  low,med,high=np.quantile(100*g[col],[.25,.5,.75])
  y=j+.31*k
  a.plot([low,high],[y,y],color=color,lw=3)
  a.scatter(med,y,color=color,s=32,label=(['All labelled','Complete, ≥100 aa'][k] if not j else None))
  a.text(high+1,y,f'{med:.1f}%',va='center',color=color)
a.set_yticks(np.arange(3)+.155,labels);a.set_xlim(0,42);a.set_ylim(2.7,-.35);a.set_xlabel('Sequence-dark genes per genome (%)')
a.legend(frameon=False,loc='lower right',fontsize=7)
z=read('../sorting_draft/results/credibility_panels/panel_fig2b.tsv')
for k,label,color in [('ctrl','Matched control',grey),('dark','Sequence-dark',teal)]:
 g=z[z.arm==k];b.plot(g.length_bin,g.coding_pct,'o-',color=color,label=label,ms=4)
b.set_ylabel('RNAcode positive (%)');b.set_xlabel('Protein length (residues)');b.tick_params(axis='x',rotation=40,labelsize=7);b.legend(frameon=False,loc='lower right',fontsize=7)
for ax,k,n in [(c,'c','Median dN/dS'),(d,'d','Median pN/pS')]:
 g=read('../sorting_draft/results/credibility_panels/panel_fig2'+k+'.tsv')
 names=['Control','Other phyla','Thermoplasmatota']
 bars=ax.barh(np.arange(3),g.iloc[:,2],height=.57,color=[grey,teal,orange])
 ax.set_yticks(np.arange(3),[f'{name}\n(n={size:,})' for name,size in zip(names,g.n_families)])
 ax.invert_yaxis();ax.bar_label(bars,fmt='%.3f',padding=3);ax.set_xlim(0,.68);ax.set_xlabel(n)
for ax,key,title in zip(axes.ravel(),'abcd',['Soil genomes','Coding evidence','Between assemblies','Within populations']):
 ax.set_title(f'{key}    {title}',loc='left',weight='bold',pad=10,fontsize=10)
 ax.grid(axis='y' if key=='b' else 'x',alpha=.16);ax.set_axisbelow(True)
for ext in ['png','pdf']:fig.savefig(o.parent/f'figures/fig_dark_credibility_reframed.{ext}',dpi=180)
