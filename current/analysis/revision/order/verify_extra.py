import pandas as pd,numpy as np
from scipy.stats import rankdata
s=pd.read_table('results/tuned.tsv.gz')
t=pd.read_table('results/tuning.tsv')
for r in t.itertuples():
 g=s[s.label.eq(r.label)]
 if r.subset=='covered':g=g[g.covered]
 assert len(g)==r.targets and g.org.nunique()==r.org
 for v in ['base','atlas','habitat','combined','prev']:
  y=g.y.values
  n=int(y.sum())
  assert abs((rankdata(g[v])[y==1].sum()-n*(n+1)/2)/(n*(len(y)-n))-getattr(r,'auc'+('C' if v=='combined' else v[0].upper())))<1e-8
  assert abs(np.mean([sum((x[v]-x.y)**2)/len(x) for _,x in g.groupby('org')])-getattr(r,v))<1e-8
print('all tuned scores checked')
p=pd.read_table('results/loci.tsv')
f=pd.read_table('../flags/rep_contamination_flags.tsv').set_index('rep')
print(f.loc[p[p.pair&p.downCOG].genome].sum(numeric_only=True))
print('shortlist')
b=pd.read_table('results/broad.tsv').set_index('center')
print(b.loc[p[p.pair].center]['-1'].value_counts())
r=pd.read_table('../oxidase/adjacent_occurrences.tsv')
r=r[r.focal_family.str.endswith('_21')]
print(r.gap_bp.describe(),(r.gap_bp<0).sum())
print(p[p.center.isin(r[r.gap_bp<0].focal_gene)].downCOG.value_counts())
w=pd.read_table('results/cog_markers.tsv')
print(w[w.release_unassigned].assign(anyhit=lambda g:g.informative>0).groupby(['stable','majority']).size())
for z in ['primary','nodepth','genus','clean','three']:
 h=pd.read_table('results/'+z+'_km.tsv.gz')
 print(z,len(h),sum((h.n0==1)&(h.n1==1)),h.weight.median(),h.agree.mean(),h.n1.min(),h.n0.min())
p=pd.read_table('../rank/ranked.tsv')
print(p[p.priority & (p.variable=='km')][['ko','pfam','direction']].to_string(index=False))
