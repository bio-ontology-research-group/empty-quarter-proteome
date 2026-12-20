import pandas as pd,sys
print(sys.version,pd.__version__)
d=pd.read_table('../P052/copies.tsv')
d=d[~d.f & d.pf.str.split(',').apply(lambda x:'YCII' in x) & (d.length/3-1).between(100,214)].copy()
print(len(d))
b=pd.read_table('../P052/bins.gz',header=None,usecols=[0,1,2,11,14],keep_default_na=False)
b.columns=['g','contig','k','up','domain']
d['k']=2*d.i-d.j
d=d.merge(b,on=['g','contig','k'],validate='m:1').dropna(subset=['gene_n'])
d=d[~d.up.isin(['COG3795','COG4941']) & ~d.domain.str.contains('Sigma70') & d.cog_n.ne('COG3795')]
d['paired']=d.strict.eq(1)&(d.end_n-d.start_n+1>=903)
d=d[d.paired|(~d.pf_n.fillna('').str.contains('Sigma70')&d.cog_n.ne('COG4941'))].copy()
d['order']=d.g.map(pd.read_table('../P050/audit.tsv').groupby('genome').order.first())
assert d.order.notna().all()
print(d.groupby('paired').g.agg(['size','nunique']))
d.to_csv('eligible.tsv',sep='\t',index=False)
def compare(d):
 d=d[d.groupby(['g','family']).paired.transform('nunique')==1].sort_values('gene').drop_duplicates(['g','family'])
 p=d[~d.paired].merge(d[d.paired],on=['g','order'])
 print('before matching',p.g.nunique(),p.order.nunique())
 p=p[((p.length_x-3)/(p.length_y-3)).between(1/1.2,1.2)]
 print(len(p),p.g.nunique(),p.order.nunique(),p.groupby('order').g.nunique())
 return p
p=compare(d)
p.to_csv('matches.tsv',sep='\t',index=False)
