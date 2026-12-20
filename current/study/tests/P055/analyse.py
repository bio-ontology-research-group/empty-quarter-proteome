from cohort import B,P,src
import gzip,sys,pandas as pd
from collections import defaultdict
def pos(r):return r[1],int(r[2]),r[5]
def after(r):return r[1],int(r[2])+(1 if r[5]=='+' else -1),r[5]
def size(r):return int(r[4])-int(r[3])+1
x=['','a','2','','','-']
assert after(x)==pos(['','a','1','','','-']) and after(x)!=pos(['','a','1','','','+'])
pilot='pilot' in sys.argv
G=open('genomes').read().split()
if pilot:G=G[:1]
D={g:{} for g in G}
for line in gzip.open('bins.gz','rt'):
 g=line.split('\t',1)[0]
 if g not in D:continue
 r=line.rstrip('\n').split('\t')
 k=pos(r)[:2]
 assert k not in D[g]
 D[g][k]=r if r[7] in [B,P] or 'SBP_bac_11' in r[14] or 'BPD_transp_1' in r[14] else None
T=pd.read_csv(src+'inputs/taxonomy_r232.tsv',sep='\t',index_col=0)
E=set(tuple(l.split()) for l in open('expected') if l.split()[0] in D)
assert E=={(g,r[6],r[7]) for g in G for r in D[g].values() if r and r[7] in [B,P]}
rows=[]
for g,d in D.items():
 a=[r for r in d.values() if r]
 b,p=([r for r in a if r[7]==f] for f in (B,P))
 c,m=([r for r in a if r[7] not in [B,P] and f in r[14].split(',')] for f in ('SBP_bac_11','BPD_transp_1'))
 if pilot:
  for r in b+p: print(r,after(r))
 t=T.loc[g];o=t.iloc[2].split(';')[3][3:]
 def hit(r,L):return int(any(after(r)==pos(s) for s in L))
 def frac(L,worst=False):
  return sum(hit(r,m) or int(worst and after(r)[:2] not in d) for r in L)/len(L) if L else None
 rows.append(dict(g=g,symmetric='SBP_bac_11' in b[0][14].split(',') and 'BPD_transp_1' in p[0][14].split(','),order=o,hq=t.iloc[0]>=90 and t.iloc[1]<=5,B=len(b),P=len(p),C=len(c),M=len(m),pair=max(hit(r,p) for r in b),anyP=max(hit(r,p+m) for r in b),reverse=max(hit(r,b) for r in p),control=frac(c),worst=frac(c,True),length=frac([r for r in c if .8<=size(r)/size(b[0])<=1.2]),ko=frac([r for r in c if b[0][13]!='-' and r[13]==b[0][13]])))
df=pd.DataFrame(rows)
if pilot:print(df.T);quit()
df.to_csv('results.csv',index=False)
s=df.query('B==1 and P==1')
u=s.query('C>0 and M>0 and order!=""')
for z in [df,s,u]:print(len(z),z[['pair','anyP','reverse']].sum().to_dict())
for v,k in [(u,'control'),(u,'worst'),(u,'length'),(u,'ko'),(u[u.hq],'control'),(u[u.symmetric],'control')]:
 v=v.dropna(subset=[k])
 h=v.groupby('order')[['pair',k]].mean()
 delta=h.pair-h[k]
 print(k,len(v),len(h),h.mean().to_dict(),delta.mean(),delta.min(),delta.max(),(delta.sum()-delta.max())/(len(h)-1),(delta.sum()-delta.min())/(len(h)-1))
 if k=='control':print(h.assign(n=v.groupby('order').size()))
