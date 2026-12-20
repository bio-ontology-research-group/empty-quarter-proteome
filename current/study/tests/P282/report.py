import pandas as pd
from scipy.stats import binomtest
w=pd.read_table('windows.tsv',dtype={'partial':str})
t=pd.read_table('pairs.tsv',dtype={'flag':str})
a=set(l.split()[0] for l in open('forward'))
assert a<=set(t.gene) and not a&set(t.control)
print(t.groupby('flag').control.nunique(),t.control.nunique())
print(binomtest(0,15).proportion_ci())
for i in sorted(a):
 r=w[w.gene==i].iloc[0]
 f=w[(w.genome==r.genome)&(w.contig==r.contig)&(w.offset==0)&(w.focal_index==r.focal_index)].iloc[0]
 print(i,r.partial,r.family,r.offset,r.strand,f.strand,r.offset*(1 if f.strand=='+' else -1))
print(t[t.control.isna()])
print(t[t.flag!='00'].length.describe())
