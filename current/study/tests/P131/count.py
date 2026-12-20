# execute from tests/P046
import sys,os,ast
sys.path.insert(0,os.getcwd())
from cached import *
import pandas as pd
m={r.id:str(r.seq).upper() for r in SeqIO.parse('all.aln','fasta')}
def col(k,i):return [j for j,x in enumerate(m[k]) if x!='-'][i]
def site(h):
 return h[0][3] if h[0][3]==h[1][3] and all(x[0]>=150 and x[1]>=250 and x[3]>=0 and x[5]>=4 for x in h) else -1
for k,s,i in [('GilR',g,124),('AknOx',a,129),('At28',t,173)]:
 assert site(call(s))==i and col(k,i)==524 and site(call(s[::-1]))==-1
print('controls pass')
d=pd.concat(pd.read_table(str(n)+'.tsv',keep_default_na=False).assign(split=n) for n in (0,1,-1))
d=d[d.pair!='?'].copy()
def score(r):
 s=m[r.gene].replace('-','')
 assert site(call(s[::-1]))==-1
 i=site(ast.literal_eval(r.maps))
 return s[i] if i>=0 and col(r.gene,i)==524 else '-'
d['aa']=d.apply(score,axis=1)
d['vi']=d.aa.isin(['V','I'])
d['miss']=d.aa=='-'
d['extra']=(d.pair=='-')&~d.miss
d.to_csv('../P131/results.tsv',sep='\t',index=False)
for f in [d,d[d.copies==1],d[(d.copies==1)&~d.flag]]:
 print('all',len(f),f.aa.value_counts().to_dict(),f.extra.sum(),sum(f.extra&f.vi))
 for n,u in f.groupby('split'):
  print(n,len(u),u.vi.sum(),u.miss.sum(),u.vi.mean(),(u.vi|u.miss).mean())
 v=f.groupby('order').agg(total=('gene','size'),VI=('vi','sum'),missing=('miss','sum'))
 print(v[v.total>=10])
