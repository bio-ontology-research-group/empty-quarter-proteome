import pandas as pd,gzip
print(pd.__version__)
a=pd.read_table('../P196/matched.tsv',names=['site','order','family','carrier','mag']).drop(columns='site').drop_duplicates().set_index('mag')
assert a.index.is_unique and len(a)==277 and a.carrier.sum()==53
def mag(i):return i.split('::')[0]
m=open('../P043/ids').read().strip()
def hits(p):return {v[0] for l in open(p) if not l.startswith('#') and (v:=l.split()) and int(v[18])-int(v[17])>=79}
h=hits('all.dom')
assert h==hits('confirm.dom')
neg={mag(i[3:]) for i in h if i.startswith('rev')}
print('reverse',len(neg))
assert len(neg)<3
f={i for i in h if not i.startswith('rev')}
fam={i:k for i,k in map(str.split,gzip.open('map.gz','rt')) if k==m or i in f}
pos={i for i,k in fam.items() if k==m}
assert set(map(mag,pos))==set(a[a.carrier==1].index) and len(pos)==53 and pos<=f
close=set()
for l in open('sim'):
 i,j,x,y,b,n,g,e=l.split()
 if float(e)<=1e-5 and int(n)*10>=7*int(b) and (int(b)-int(g))*5>=4*max(int(x),int(y)):close.add(i)
assert pos<=close
b=pd.DataFrame([(i,mag(i),fam[i],i in close) for i in sorted(f)],columns=['gene','mag','cluster','close'])
b.to_csv('results.tsv',index=False,sep='\t')
z=a[a.carrier==0].join(pd.read_table('../../../analysis/sorting_draft/inputs/genome_traits.tsv',index_col=0)[['completeness','contamination']])
b=b[b.mag.isin(z.index)]
print('genes clusters close',len(b),b.cluster.nunique(),b.close.sum())
z['hit']=z.index.isin(b.mag)
z['other']=z.index.isin(b[~b.close].mag)
z['n']=1
cols=['n','hit','other']
print(z.groupby('order')[cols].sum())
for y in [z,z.query('completeness>=90 & contamination<=5')]:
 print(y[cols].sum(),y[y.other].order.nunique(),y[y.other].family.nunique())
for c in cols[1:]:
 r=[z[z.order!=k][c].mean() for k in z.order.unique()]
 print(c,min(r),max(r))
z.to_csv('species.tsv',sep='\t')
