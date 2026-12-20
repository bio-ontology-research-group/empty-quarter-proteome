import pandas as pd,numpy as np,sys
print(sys.version,pd.__version__,np.__version__)
D='../../../analysis/sorting_draft/inputs/'
t=pd.read_table(D+'taxonomy_r232.tsv',index_col=0)
a=pd.read_table(D+'genome_traits.tsv',index_col=0)
v=pd.read_table('coverage',names=['g','total','labelled'],index_col=0)
assert all(u.index.is_unique for u in (t,a,v))
t['tax']=t.iloc[:,2].str.split(';').str[3]
t['hq']=(t.checkm_completeness>=90)&(t.contamination<=5)
t=t.join(a[['n50','trip','gc_pct','n_cds']]).join(v)
t['frac']=t.labelled/t.total
t['log']=np.log2(t.n50)
cols=['checkm_completeness','contamination','log','gc_pct','frac']
t['ok']=t.frac.ge(.2)&np.isfinite(t[cols]).all(axis=1)&t.trip.notna()
m=pd.read_table('../P062/results.tsv')
f=m[m.use].set_index('g')
print(len(v),len(t),len(a),t.ok.sum(),t.loc[f.index].ok.sum(),t.frac.describe(),(t.total/t.n_cds).describe())
assert t.loc[f.index].ok.all()
assert (t.loc[f.index].tax==f.order).all()
F=open('../P044/ids').read().strip()
def separate(x):return x.ko.str.contains(r'\bK00405\b')&x.family.ne(F)
assert separate(pd.DataFrame(dict(ko=['ko:K00405']*2+['ko:K004050'],family=[F,'alt','alt']))).tolist()==[False,True,False]
x=pd.read_table('../P062/genes.gz',compression='gzip',header=None,keep_default_na=False)
x.columns='g c i start end strand gene family dark id product og cog ko pfam desc'.split()
assert set(x[x.family==F].gene)==set(m.gene)
t['N']=t.index.isin(x[x.ko.str.contains(r'\bK00404\b')].g)
assert (t.loc[f.index].N==f.N).all()
o=x[separate(x)].copy()
e=pd.read_table('flanks.gz',compression='gzip',names=['g','c','i','gene'])
assert set(o.gene)<=set(e.gene)
o=o.join(e.groupby(['g','c']).i.agg(['min','max']),on=['g','c'])
o['internal']=(o.i>o['min'])&(o.i<o['max'])
o['length']=o.end-o.start+1
o['strict']=o.internal&o.length.between(450,1050)&o.ko.eq('ko:K00405')&o.pfam.str.split(',').apply(lambda p:'FixO' in p)
t['O']=t.index.isin(o.g)
t['strict']=t.index.isin(o[o.strict].g)
r=t.loc[f[~f.N].index].sort_index()
assert len(r)==38
p=t.loc[f[f.pair].index]
o[o.g.isin(f.index)].to_csv('calls.tsv',sep='\t',index=False)
r.to_csv('cases.tsv',sep='\t')
print('paired',len(p),p.strict.sum())
for b in (r,r[r.hq]):
 print(len(b),b.O.sum(),b.strict.sum())
 q=b.groupby('tax').O.agg(['size','sum','mean'])
 print(q)
 w=q['mean'];print(w.mean(),((w.sum()-w)/(len(w)-1)).agg(['min','max']))
c=t[t.ok&~t.N&~t.index.isin(m.g)].sort_index()
print('control pool',len(c))
pairs=[]
for i,row in r.iterrows():
 b=c[(c.tax==row.tax)&(c.trip==row.trip)&(c.hq==row.hq)]
 d=b[cols].sub(t.loc[i,cols].astype(float)).abs().div([10,5,1,5,.1])
 d=d[d.max(axis=1)<=1]
 if d.empty:continue
 j=d.sum(axis=1).idxmin()
 pairs.append([i,j,row.tax,int(row.O),int(c.loc[j,'O'])])
 c=c.drop(j)
z=pd.DataFrame(pairs,columns=['carrier','control','tax','caseO','controlO'])
z.to_csv('pairs.tsv',sep='\t',index=False)
diff=(z.caseO-z.controlO).groupby(z.tax).mean()
print(len(z),z.caseO.sum(),z.controlO.sum(),diff, diff.mean(),np.quantile(np.random.default_rng(287).choice(diff.values,(20000,len(diff))).mean(axis=1),[.025,.975]))
