from Bio import Align, __version__
from Bio.Align import substitution_matrices
import csv,gzip,collections,statistics
B,T=open('ids').read().split()
D={B:{},T:{}};partial={}
for l in gzip.open('members.gz','rt'):
 if l.startswith('>'):
  name=l[1:].split()[0]
  if len(l.split())==1:f=name
  else:
   D[f][name]='';partial[name]=l.split('partial=')[1][:2]
 else:D[f][name]+=l.strip().rstrip('*')
print(__version__)
for f,v in D.items():print(f,len(v),statistics.median(map(len,v.values())))
a=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
def compare(x,y):
 h=a.align(x,y)[0]
 n=sum(e-s for s,e in h.aligned[0])
 return h.counts().identities/n,n/max(len(x),len(y))
assert compare('MKT','MKT')==(1,1)
for r in csv.DictReader(open('cases.csv')):
 if r['run']=='1' and r['family']==T:
  g=r['upstream'];x=D[T][g];assert partial[g]=='00' and len(x)*3+3==int(r['span'])
  v=[(*compare(x,y),k) for k,y in D[B].items()]
  print(g,len(x),max(collections.Counter(x).values())/len(x),max((z for z in v if z[1]>=.8),default=None),any(i>=.7 and c>=.8 for i,c,k in v))
