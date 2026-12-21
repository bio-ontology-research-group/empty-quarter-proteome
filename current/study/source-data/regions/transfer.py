"""Audit original selections. No new family selection or significance test."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse.csgraph import connected_components
root=Path(__file__).resolve().parent
def read(n):return pd.read_table(root/n,float_precision='round_trip')
a=read('attrition.tsv.gz')
for sub in ['remove','control546','without45']:
    ok=np.ones(len(a),bool)
    for test in ['screen','tree','robust']:
        n=sub+'_'+test
        ok &= (a[n+'_t']*a.direction>0)&(a[n+'_q']<.05)
    a[sub]=ok
print(a.groupby('contrast')[['remove','control546','without45','303','304']].sum())
print(a[['remove','control546','without45','303','304']].sum())
t=read('traits.tsv.gz').set_index('genome')
s=read('training-sites.tsv.gz').set_index('genome').loc[t.index]
tax=read('genera.tsv').set_index('genome').loc[t.index].genus
named=tax.str.len().gt(3).values
genus=pd.factorize(tax.where(named,t.index))[0]
strata=pd.factorize(t.stratum)[0]
cov=t[['completeness','contamination','size']].values
f=read('families.tsv.gz').set_index('family').members
p=read('predictions.tsv').set_index(['region','key','family'])
data=read('disjoint.tsv')
rows=[]
sets=[]
for (r,k),frame in data.groupby(['region','key']):
    training=s[k+r].values
    train=training>=10
    y=t[k+r+'1'].values
    test=np.isfinite(y)&~t.flag.values
    eligible=test&~train
    total=read(k+'-total.tsv.gz').set_index('site')
    inside=read(k+'.tsv.gz').set_index('site').region==r
    local=total.loc[inside,t.index].mean().values
    outside=total.loc[~inside,t.index].mean().values
    print(r,k,eligible.sum(),sum(eligible&(training>0)))
    for row in frame.itertuples():
        x=t.index.isin(f[row.family].split(','))
        sign=p.loc[(r,k,row.discovery),'hit']
        def fit(mask):
            g=strata[mask]
            b=x[mask]
            if min(b.sum(),(~b).sum())<5 or len(set(g[b])&set(g[~b]))<3:return np.nan
            w=np.column_stack([b,cov[mask],y[mask]])
            for j in range(5):w[:,j]-=np.bincount(g,w[:,j])[g]/np.bincount(g)[g]
            return sign*np.linalg.lstsq(w[:,:4],w[:,4],rcond=None)[0][0]
        def top(v):
            ids=np.flatnonzero(x&(sign*v>0))
            return set(ids[np.argsort(-sign*v[ids],kind='stable')[:3]])
        left,right=top(local),top(outside)
        related=np.isin(genus,genus[x&train&named])
        disjoint=fit(eligible)
        strict=fit(eligible&named&~np.isin(genus,genus[train&named]))
        carrier=fit(eligible&~(x&related))
        members=eligible&x
        if row.hit and np.isfinite(disjoint):sets.append(members)
        rows.append([r,k,row.discovery,row.family,row.hit,len(left),len(right),len(left&right),fit(test),disjoint,carrier,strict,fit(test&(training==0)),members.sum(),sum(related&members),sum(members&~named)])
z=pd.DataFrame(rows,columns='region key discovery family hit nlocal noutside overlap matched species carrier_genus named_genus zero carriers related unnamed'.split())
z.to_csv(root/'transfer.tsv',sep='\t',index=False)
h=z[z.hit]
print('all reads',h.groupby('region').agg({'nlocal':'min','noutside':'min','overlap':lambda x:sum(x==0)}))
for metric in ['matched','species','carrier_genus','named_genus','zero']:
    print(metric,h.groupby(['region','key'])[metric].agg(['count',lambda x:sum(x>0),'median']))
    pair=z.pivot(index=['region','key','discovery'],columns='hit',values=metric).dropna()
    print('paired',pair.groupby(level=[0,1]).size(),(pair>0).sum().tolist(),pair.median().tolist())
q=h.dropna(subset=['species']).reset_index(drop=True)
print('totals',q.carrier_genus.count(),(q.carrier_genus>0).sum(),q.carrier_genus.median(),(q.related/q.carriers).median(),q.unnamed.sum())
v=np.array(sets,dtype=int)
inter=v@v.T
jac=inter/(v.sum(1)[:,None]+v.sum(1)-inter)
for cutoff in [.2,.3,.5]:
    n,labels=connected_components(jac>=cutoff,directed=False)
    means=q.groupby(labels).species.mean()
    print(cutoff,n,np.bincount(labels).max(),v.any(0).sum(),(means>0).sum(),q.loc[labels==np.bincount(labels).argmax()].key.value_counts().to_dict())
assert len(q)==63 and (q.species>0).sum()==44
assert q.carrier_genus.count()==25 and (q.carrier_genus>0).sum()==14
assert not h.named_genus.notna().any() and not h.zero.notna().any()
assert a.groupby('contrast').remove.sum().tolist()==[25,153,88,304]
assert a['303'].sum()==57 and a['304'].sum()==419
