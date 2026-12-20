from cohort import *
import pandas as pd
d=pd.read_csv('results.csv',index_col=0)
a=set();c=collections.Counter()
for l in gzip.open(src+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'):
 if not l.startswith(B):continue
 f,g,t,i,o,j,start,end,s,name,fam,*rest=l.strip().split('\t')
 if g not in d.index:continue
 if o=='0':strand=s;gene=name;c[g]+=1
 if fam==P and abs(int(o))==1:
  a.add((g,t,int(j)-int(o),int(o),s))
h=set()
for l in gzip.open(src+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'):
 if not l.startswith(B):continue
 f,g,t,i,o,j,start,end,s,*_=l.split('\t')
 if o=='0' and (g,t,int(i),1 if s=='+' else -1,s) in a:h.add(g)
assert h==set(d.query('pair==1').index)
print(len(h),len(c))
print(d.query('B==1 and P==1 and C>0 and M>0').groupby('order').size().value_counts())
for l in open(src+'../submission/files/SupplementaryData3.tsv'):
 if l.startswith((B,P)):print(l.split('\t')[29:35])
