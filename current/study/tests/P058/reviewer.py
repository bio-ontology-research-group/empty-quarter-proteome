"""Run python3 reviewer.py from tests/P058 with the extracted window.gz."""
import sys
import pandas as pd
import numpy as np
from pathlib import Path
src = Path('../../../analysis/sorting_draft/inputs')
target = 'V45PRr1__self_SemiBin_488::V45PRr1_161295_16'
offsets = [1,-2,-1,2]
cols = 'g c i start end strand gene fam cog pfam'.split()

def annotate(w):
    key = ['g','c','i']
    d = w.set_index(key)
    assert d.index.is_unique
    a = w[w.fam.eq(target)|w.pfam.str.split(',').map(lambda x:'Sulfate_transp' in x)].copy()
    a['focus'] = a.fam.eq(target)
    a['complete'] = True
    a['length'] = (a.end-a.start).abs()+1
    assert a.strand.isin(['+','-']).all()
    for k in offsets:
        q = a[key].copy()
        q.i += np.where(a.strand.eq('+'),k,-k)
        b = d.reindex(pd.MultiIndex.from_frame(q)).set_axis(a.index)
        a['complete'] &= b.gene.notna()
        same = a.strand.eq(b.strand)
        a[k] = b.pfam.eq('Usp') & same
        if k==1:
            a['either'] = b.pfam.eq('Usp')
            a['unknown'] = same & b.pfam.isin(['-','','NA'])
    return a

toy = pd.DataFrame([['x','c',i,0,1,'-',str(i),target if i==3 else 'other','-', 'Usp' if i==2 else '-'] for i in range(1,6)],columns=cols)
assert annotate(toy).iloc[0].loc[['complete',*offsets]].tolist()==[True,True,False,False,False]
toy.loc[1,'strand']='+'
toy.loc[4,'c']='d'
assert annotate(toy).iloc[0].loc[['complete','either',1]].tolist()==[False,True,False]
print('pilot passed',sys.version,pd.__version__,np.__version__)
if '--pilot' in sys.argv:
    sys.exit()

w = pd.read_csv('window.gz',sep='\t',header=None,usecols=[0,1,2,3,4,5,6,7,11,14],na_filter=False,quoting=3)
w.columns=cols
a=annotate(w)
f=a[a.focus]
print('records, candidates, focal, either, same',len(w),len(a),len(f),f.either.sum(),f[1].sum())
t=pd.read_csv(src/'taxonomy_r232.tsv',sep='\t',index_col='genome')
a['order']=a.g.map(t.canonical_gtdb_r232_classification.str.extract(r'o__([^;]+)',expand=False))
a['hq']=a.g.map(pd.read_csv(src/'mag_index.tsv',sep='\t',index_col='mag_id').quality_tier)=='HQ'
a=a[a.complete & ~a.fam.isin(['','-']) & a.order.notna()]
s=a[a.cog.eq('COG0659') & a.pfam.eq('STAS,Sulfate_transp')]

def compare(label,x):
    v=x.groupby(['order','g','focus'])[offsets].mean().unstack().dropna()
    if v.empty:
        print(label,'no matched genomes')
        return
    left=v.xs(True,level=1,axis=1)
    right=v.xs(False,level=1,axis=1)
    z=(left-right).groupby(level=0).mean()
    boot=np.random.default_rng(58).choice(z[1].to_numpy(),size=(10000,len(z))).mean(axis=1)
    print(label,len(v),len(z),left[1].groupby(level=0).mean().mean(),right[1].groupby(level=0).mean().mean(),z.mean().tolist(), 'CI',np.quantile(boot,[.025,.975]),'min omission',(z[1].sum()-z[1].max())/(len(z)-1),'gap',z[1].mean()-z.mean().iloc[1:].mean())
    if label=='primary':
        print(x[x.g.isin(v.index.get_level_values('g'))].focus.value_counts())
        print(z.assign(n=v.groupby(level=0).size()).to_string())

compare('primary',s)
compare('HQ',s[s.hq])
b=s.copy()
b[1] |= b.unknown & ~b.focus
compare('unknown',b)
m=s[s.focus].reset_index().merge(s[~s.focus].reset_index(),on='g')
m=m[m.length_y.between(.8*m.length_x,1.2*m.length_x)]
compare('length any qualifying pair',s.loc[np.union1d(m.index_x,m.index_y)])
compare('broad',a[a.pfam.str.contains('Sulfate_transp')])
