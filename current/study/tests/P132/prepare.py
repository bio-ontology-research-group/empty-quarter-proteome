import sys,gzip,runpy,platform
from pathlib import Path
import numpy as np,pandas as pd,scipy
print(platform.python_version(),np.__version__,pd.__version__,scipy.__version__)
def classify(c):
 if len(c)>1:return 'multi-mixed' if set(c)&set('VI') and set(c)-set('VI-?') else 'multi-other'
 if c in 'VI':return 'selected'
 return {'?':'partial','-':'unplaced'}.get(c,'other')
assert [classify(x) for x in ('V','I','-','?','VV','VA','L')]==['selected','selected','unplaced','partial','multi-other','multi-mixed','other']
root=Path('../../../analysis')
inp=root/'sorting_draft/inputs'
def read(p,key):return pd.read_table(p,index_col=key,low_memory=False)
d=pd.read_csv('../P046/ids',sep=' ',names=['genome','gene']).set_index('gene')
q=read('../P131/results.tsv','gene')
assert d.index.is_unique and len(d)==996 and q.index.is_unique and d.loc[q.index].genome.eq(q.genome).all()
d=d.join(q[['aa','length']]).fillna({'aa':'?'})
roster=d.groupby('genome').agg(aa=('aa',''.join),length=('length','first'))
roster['group']=roster.aa.map(classify)
print(roster.group.value_counts())
m='58Sr1__single_SemiBin_123::58Sr1_980504_63'
with gzip.open(inp/'og_by_species.tsv.gz','rt') as f:
 ids=next(l for l in f if l.startswith(m+'\t')).strip().split('\t')[2].split(',')
assert set(ids)==set(roster.index) and len(ids)==718 and sum(roster.group=='selected')==388
t=read(inp/'genome_traits.tsv','mag')[['size_bp','completeness','contamination']]
t['size']=np.log10(t.size_bp*100/t.completeness)
tax=read(inp/'taxonomy_r232.tsv','genome').iloc[:,-1].str.split(';',expand=True).iloc[:,:5]
tax=tax.replace(r'^.__$|^.__NA$',np.nan,regex=True)
t['order']=tax[3].fillna('missing')
t['family']=tax[4].fillna(tax.ffill(axis=1)[3]+'|'+t.order).fillna('none')
t=t.join(roster)
t['group']=t.group.fillna('absent')
t['x']=(t.group!='absent').astype(int)
r=runpy.run_path(str(root/'revision/batch/refit.py'))
ds,a,names,excluded=r['load']()
sites,y=r['comparison_sites'](ds[ds.batch_status=='complete'],a,r['PAIRS'][1],True)
print(len(sites),'same batch sites')
b=pd.DataFrame(dict(RD_all=r['average_finite'](y),RD_all_n=np.isfinite(y).sum(0)),index=names)
for k,p,expected in [('original',read(inp/'q4_species_pref.tsv','mag'),-8.215),('batch',b,-7.771355)]:
 z=t.join(p[['RD_all','RD_all_n']])
 z=z[(z.RD_all_n>=10)&np.isfinite(z.RD_all)&~z.index.isin(excluded)&z.completeness.notna()].copy()
 print(k,len(z),z.group.value_counts())
 assert z.groupby('family').order.nunique().max()==1
 v=z[['x','size','completeness','contamination','RD_all']]
 u=(v-v.groupby(z.family).transform('mean')).to_numpy()
 X=u[:,:4];Y=u[:,4]
 beta=np.linalg.lstsq(X,Y,rcond=None)[0]
 se=np.sqrt(np.linalg.inv(X.T@X)[0,0]*sum((Y-X@beta)**2)/(len(z)-z.family.nunique()-4))
 print('replay',beta[0],beta[0]/se)
 assert abs(beta[0]/se-expected)<.001
 h=z[z.group.isin(['absent','selected'])]
 o=h[h.groupby('family').x.transform('nunique')>1]
 print('informative',len(o),o.x.sum(),o.family.nunique(),o.order.nunique(),(o.order=='missing').sum())
 assert h.x.sum()>=100 and len(z)-len(h)>=30 and o.order.nunique()>=10
 z.to_csv(k+'.tsv',sep='\t')
