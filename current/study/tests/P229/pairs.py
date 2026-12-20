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
from collections import Counter
d=pd.read_table('loci.tsv').query('six')
genes=set(d.gene)|set(d.focal)
domains=Counter(fields[0] for l in open('../P198/all.dom') if not l.startswith('#') and (fields:=l.split()) and int(fields[18])-int(fields[17])>=79)
assert len(genes)==14 and all(domains[g]==1 for g in genes)
seq={g:s.rstrip('*') for g,s in fasta('../P198/hits.fa').items() if g in genes}
assert all(seq[g]==fasta('../P043/all.fa')[g] for g in d.focal)
h=align(seq)
def score(r):
 s=seq[r.gene]; assert len(s)==r.length
 v=h[r.gene]
 def motif(z):return s[z[0]:z[1]+1] if z[0]>=0 and z[1]==z[0]+1 else '-'
 opts=a.align(ref[:117]+'XX'+ref[119:],s)
 coords=sorted({tuple(int(x.indices[1,i]) if i>=0 else -1 for i in x.inverse_indices[0][117:119]) for x in opts}) if len(opts)<10000 else []
 stable=coords==[v] and motif(v)!='-'
 reg=s[int(r.start80)-1:len(s)-int(r['tail'])] if pd.notna(r.mag) else ''
 return [v,coords,len(opts),motif(v),stable and hit(motif(v)),not stable,hit(motif(pair(s,ref))),any(x in s for x in ('DV','DI')),sum(hit(reg[i:i+2]) for i in range(len(reg)-1))/max(1,len(reg)-1)]
r=pd.DataFrame([dict(gene=g,length=len(seq[g]),mag=None) for g in sorted(genes)])
r['profile coords n motif yes unknown plain anywhere fraction'.split()]=pd.DataFrame([score(v) for _,v in r.iterrows()])
r.drop(columns=['mag','fraction']).to_csv('scores.tsv',index=False,sep='\t')
z=r.set_index('gene')
for k in ['gene','focal']:
 d[k+'site']=d[k].map(z.motif.mask(z.unknown,'?'))
print(d[['order','quality','genesite','focalsite']])
print(r[['yes','unknown','plain','anywhere']].sum())
