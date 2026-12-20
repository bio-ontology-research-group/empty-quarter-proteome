from cohort import *
import pandas as pd
print(pd.__version__)
t=pd.read_table(d+'taxonomy_r232.tsv',index_col=0).loc[open('ids').read().split()]
o=t.iloc[:,-1].str.split(';').str[3].str[3:]
q=(t.checkm_completeness>=90)&(t.contamination<=5)&~t.index.isin(open(d+'excluded_genomes.txt').read().split())&o.fillna('').ne('')
def flags(k,f,p,h):
 k=k.split(',')
 return [f==B,f==B and 'ko:K00836' in k,'ko:K06720' in k,'Ectoine_synth' in h.split(','),'ectoine synthase' in p.lower(),'ko:K13745' in k]
assert all(flags('ko:K00836,ko:K06720,ko:K13745',B,'L-Ectoine synthase','Ectoine_synth'))
assert not any(flags('ko:K00836,ko:K067200,ko:K137450',C,'','Ectoine_synthX'))
a={g:[0]*6 for g in t.index}
for l in gzip.open('bins.gz','rt'):
 r=l.rstrip('\n').split('\t')
 assert r[7]!=C
 for i,v in enumerate(flags(r[13],r[7],r[10],r[14])):a[r[0]][i]+=v
u=pd.DataFrame.from_dict(a,orient='index',columns=['family','B','C','domain','product','D'])
assert u.family.min()>0
u['synth']=u[['C','domain','product']].max(axis=1)
u['quality']=q
u['order']=o
u.to_csv('bins.tsv',sep='\t')
for z in [u,u[q],u[q & u.synth.eq(0)],u[q & u.synth.eq(0)&u.B.gt(0)]]:
 print(len(z),z.order.nunique(),(z.iloc[:,:7]>0).sum().to_dict(),z[z.D>0].order.nunique())
