import csv,subprocess,io
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
def fasta(f):return {r.id:str(r.seq) for r in SeqIO.parse(f,'fasta')}
ref=fasta('../P043/pilot.fa')['1W7D']
assert ref[117:119]=='DV'
a=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
def pair(s,r=ref[:117]+'XX'+ref[119:]):
 x=a.align(r,s)[0]
 return tuple(int(x.indices[1,i]) if i>=0 else -1 for i in x.inverse_indices[0][117:119])
def align(t):
 raw=subprocess.check_output(['hmmalign','--outformat','afa','../P043/fas.hmm','-'],input='>fdp\n'+ref+'\n'+''.join('>'+i+'\n'+s+'\n' for i,s in t.items()),text=True)
 z=fasta(io.StringIO(raw))
 cols=[j for j,c in enumerate(z['fdp']) if c.isalpha()][117:119]
 assert all(z['fdp'][j].isupper() for j in cols)
 return {i:tuple(sum(c.isalpha() for c in s[:j]) if s[j].isalpha() else -1 for j in cols) for i,s in z.items()}
toy={'self':ref,'control':ref[:117]+'AA'+ref[119:]}
assert all(x==(117,118) for x in [*align(toy).values(),*map(pair,toy.values())])
def hit(s):return s in ('DI','DV')
assert not hit(toy['control'][117:119]) and hit(ref[117:119])
print('pilot passed')
import pandas as pd,sys,Bio
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.sparse import csr_matrix
import scipy
print(sys.version,Bio.__version__,pd.__version__,scipy.__version__)
b=pd.read_table('../P227/joined.tsv').query('joint and short').copy()
b.order=b.order.str.removeprefix('o__')
p=pd.read_table('../P043/calls.tsv').query('pick==1 and complete==1')
p=p[p.order.isin(b.order)].rename(columns={'id':'gene'})
assert len(p)==5 and p.order.nunique()==5 and len(b)==49
def match(d):
 m=pd.crosstab(d.order,d.cluster)
 return sum(maximum_bipartite_matching(csr_matrix(m.values))>=0) if len(m) else 0
assert match(b)>=3
seq=fasta('../P226/target.fa')|fasta('../P043/all.fa')
d=pd.concat([b,p],ignore_index=True)
h=align({i:seq[i] for i in d.gene})
def score(r):
 s=seq[r.gene]; assert len(s)==r.length
 v=h[r.gene]
 def motif(z):return s[z[0]:z[1]+1] if z[0]>=0 and z[1]==z[0]+1 else '-'
 opts=a.align(ref[:117]+'XX'+ref[119:],s)
 coords=sorted({tuple(int(x.indices[1,i]) if i>=0 else -1 for i in x.inverse_indices[0][117:119]) for x in opts}) if len(opts)<10000 else []
 stable=coords==[v] and motif(v)!='-'
 reg=s[int(r.start80)-1:len(s)-int(r['tail'])] if pd.notna(r.mag) else ''
 return [v,coords,len(opts),motif(v),stable and hit(motif(v)),not stable,hit(motif(pair(s,ref))),any(x in s for x in ('DV','DI')),sum(hit(reg[i:i+2]) for i in range(len(reg)-1))/max(1,len(reg)-1)]
d['profile coords n motif yes unknown plain anywhere fraction'.split()]=pd.DataFrame([score(r) for _,r in d.iterrows()])
d=d['gene order cluster mag codon length profile coords n motif yes unknown plain anywhere fraction'.split()]
d.to_csv('scores.tsv',sep='\t',index=False)
p=d[d.mag.isna()]
print(p[['order','motif','yes','unknown']])
b=d.dropna(subset=['mag'])
print('shared positive',sorted(set(p[p.yes].order)&set(b[b.yes].order)))
def describe(t):
 y=t[t.yes]
 print(len(t),t.mag.nunique(),len(y),y.mag.nunique(),t[t.yes|t.unknown].mag.nunique(),y.cluster.nunique(),match(y))
describe(b)
for o,t in b.groupby('order'):
 print(o);describe(t);describe(b[b.order!=o])
print('ATG');describe(b[b.codon=='ATG'])
print(b[['length','plain','anywhere','fraction','n']].agg(['min','max','mean','sum']))
print(pd.crosstab(b.motif,b.unknown))
