import pandas as pd,numpy as np,sys
print(sys.version,pd.__version__,np.__version__)
def classify(w,k,d):
 sign=1 if w[0][0]=='+' else -1
 hits=[i for i in [-2,-1,1,2] if w[i][1]==k]
 if len(hits)!=1:return 'missing' if not hits else 'multiple'
 i=hits[0]
 if w[i][0]!=w[0][0]:return 'opposite'
 return {d:'expected',-d:'mirror'}.get(i*sign,'other')
for s,m in [('+',1),('-',-1)]:
 w={i*m:(s,{-2:'p',1:'t'}.get(i,'-')) for i in range(-2,3)}
 assert classify(w,'p',-2)==classify(w,'t',1)=='expected' and classify(w,'t',-1)=='mirror'
I='../../../analysis/sorting_draft/inputs/'
t=pd.read_table(I+'taxonomy_r232.tsv',index_col=0).iloc[:,-1].str.split(';').str[3]
bad=set(open(I+'excl_pass90.txt').read().split())
x=pd.read_table('../P086/windows.tsv',keep_default_na=False)
rows=[]
for g,h in x.groupby('genome'):
 if (h.offset==0).sum()!=1:continue
 w={r.offset:(r.strand,r.ko) for r in h.itertuples()}
 if not set(range(-2,3))<=w.keys():continue
 rows.append([g,t[g],g not in bad,classify(w,'ko:K05343',1),classify(w,'ko:K00156',-2)])
 if len(rows)==1:print(rows,w)
a=pd.DataFrame(rows,columns='genome order quality treS poxB'.split())
a.to_csv('results.tsv',index=False,sep='\t')
print(len(a),a.order.isna().sum(),(a.order=='o__').sum())
a=a[a.order.notna()&(a.order!='o__')]
print(pd.crosstab(a.treS,a.poxB))
for c in ['treS','poxB']:
 b=a[~a[c].isin(['missing','multiple'])].copy()
 b['ok']=b[c]=='expected'
 u=b.groupby('order').ok.agg(['sum','size'])
 print(c,u,len(b),b.ok.sum(),b[b.quality].ok.agg(['size','sum']))
 if len(b)<20 or len(u)<3:continue
 r=np.random.default_rng(87).choice(u.values,size=(20000,len(u)),axis=0).sum(axis=1)
 print(np.quantile(r[:,0]/r[:,1],[.0125,.9875]),((b.ok.sum()-u['sum'])/(len(b)-u['size'])).min())
