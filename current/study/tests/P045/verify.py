from Bio import SeqIO
from collections import Counter
import gzip,pandas as pd
ids=dict((g,a) for a,g in map(str.split,open('ids')))
cnt=Counter(ids.values())
hits=pd.read_table('hits.tsv',header=None)
hit=set(hits.loc[(hits[2]>=40)&(hits[3]>=50),1])
assert not hit.intersection(ids)
r=[]
keep=set(ids)|hit
for x in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
 if x.id not in keep:continue
 s=str(x.seq)
 sites=[(i,''.join(s[i+j] for j in (0,3,21,24))) for i in range(len(s)-24) if s[i]=='C']
 full='partial=00' in x.description and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
 r.append([x.id,x.id.split('::')[0],full,x.id in ids,len(s),any(m=='CCCC' for i,m in sites),any(m=='CCCC' and i>=max(90,len(s)-65) for i,m in sites)])
d=pd.DataFrame(r,columns='gene genome full focal length canonical restricted'.split()).set_index('gene')
q=pd.read_table('calls.tsv').set_index('gene').loc[d.index]
assert (d.canonical==(q.allsite=='four')).all() and (d.restricted==(q.site=='four')).all()
x=d[d.full&d.focal]
print(len(x),x.canonical.sum(),x.length.min(),x.length.max(),x.restricted.sum(),len(d[d.focal & d.canonical]))
a=x[x.restricted & (x.genome.map(cnt)==1)]
z=q[~q.m10 & q.use & q.genome.isin(a.genome)]
print(z.groupby(['family','site','flagged']).size(),z.genome.nunique(),z.family.nunique())
print('all complete partners',q[q.use].genome.nunique(),q[q.use].length.agg(['min','max']))
print('m10 in length window',x.length.between(110,190).sum())
