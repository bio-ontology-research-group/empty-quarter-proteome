"""Intervals that include the three biological series (C, E, F): each draw resamples genomes and series with
replacement. Run in analysis/revision/discovery after expression.py."""
import pandas as pd,numpy as np
t=pd.read_table('raw/cds.tsv');t['mag']=t.ct.str.split(':').str[0]
r=pd.read_table('raw/PRJEB52014.tsv')
r['time']=r.sample_alias.str[9:-2].astype(float);r['rep']=r.sample_alias.str[8]
Y=np.array([np.load('raw/rna/'+i+'.npy') for i in r.run_accession]).T
p=np.loadtxt('results/matches.tsv',dtype=int)
X=Y[p];m=pd.factorize(t.mag.values[p[:,0]])[0];G=m.max()+1
phases=[('early',[.25,.5]),('dry',[0]),('late',[55]),('drying',[29,39])];ref=[3,6,12]
def table(times,rep):
 V=X[:,:,(r.time.isin(times)&r.rep.eq(rep)).values].sum(2)
 return np.stack([np.bincount(m,V[:,0],G),np.bincount(m,V[:,1:].mean(1),G)],1)
T={(ph,rep):np.hstack([table(ts,rep),table(ref,rep)]) for ph,ts in phases for rep in 'CEF'}
def ratio(z):
 a,b,c,d=z.T;tot=np.maximum(a+b+c+d,1);return (a*d/tot).sum()/(b*c/tot).sum()
rng=np.random.default_rng(20261223);rows=[]
for ph,_ in phases:
 per={rep:ratio(T[ph,rep]) for rep in 'CEF'}
 full=sum(T[ph,rep] for rep in 'CEF')
 draws=[]
 for _ in range(4000):
  g=rng.integers(0,G,G);s=rng.choice(list('CEF'),3)
  draws.append(ratio(sum(T[ph,x] for x in s)[g]))
 lo,hi=np.nanquantile(draws,[.025,.975])
 rows.append([ph,ratio(full),lo,hi,per['C'],per['E'],per['F']])
o=pd.DataFrame(rows,columns='phase OR low high C E F'.split())
o.to_csv('results/replicate_rna.tsv',sep='\t',index=False);print(o.round(3).to_string(index=False))
