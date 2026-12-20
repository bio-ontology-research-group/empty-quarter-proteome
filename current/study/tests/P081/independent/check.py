import gzip,csv,collections,sys,Bio
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio import pairwise2
from Bio.Align import substitution_matrices
print(Bio.__version__,sys.version)
M=substitution_matrices.load('BLOSUM62')
T={r['gene_n']:r for r in csv.DictReader(open('../../P053/targets'),delimiter='\t')}
G={r['g'] for r in T.values()}
D={r[6]:r for r in csv.reader(gzip.open('../../P052/bins.gz','rt'),delimiter='\t') if r[0] in G and r[11]=='COG4941'}
S={}
for fn in ['../../P053/members.gz','../members.gz']:
 for h,s in SimpleFastaParser(gzip.open(fn,'rt')):
  if not s: continue
  g,start,end,strand,more=h.split(' # ')
  if g not in D:continue
  assert [start,end,'+' if strand=='1' else '-']==D[g][3:6],g
  s=s.removesuffix('*')
  assert len(s)*3+3==int(end)-int(start)+1
  if 'partial=00' in more and set(s)<=set('ACDEFGHIKLMNPQRSTVWY'):S[g]=s
R={g for g in T if g in S and len(S[g])>=300}
print(len(T),len(G),len(D),len(S),len(R))
def positions(q,t):
 a,b,_,l,r=pairwise2.align.localds(q,t,M,-11,-1,one_alignment_only=True)[0]
 p=set();j=-1;k=0
 for i,(u,v) in enumerate(zip(a,b)):
  if v!='-':j+=1
  if l<=i<r and u!='-' and v!='-':
   p.add(j);k+=u==v
 if len(p)>=40 and 10*len(p)>=7*len(q) and 5*k>=2*len(p):return p
def classify(a,b,t):
 x=positions(a,t)
 if not x:return '-'
 y=positions(b,t)
 if not y:return '-'
 m=min(len(x),len(y));o=len(x&y)
 if 2*o>=m:return 'dup'
 if 10*o<=m and 5*len(x|y)>=4*len(t):return 'ordered' if min(x)<min(y) else 'reverse'
 return 'other'
s=S[sorted(R)[0]]
assert classify(s[:160],s[160:],s)=='ordered' and classify(s[:160],s[:160],s)=='dup' and classify(s[160:],s[:160],s)=='reverse'
for a,b in sorted([(u,v) for u,i in D.items() for v,j in D.items() if i[:2]==j[:2] and i[5]==j[5] and int(i[2])+1==int(j[2])]):
 gap=int(D[b][3])-int(D[a][4])-1
 if D[a][5]=='-':a,b=b,a
 print(a,b,gap,T[a]['f'],len(S[a]),len(S[b]),flush=True)
 if max(len(S[a]),len(S[b]))>=300 or not -60<=gap<=120:continue
 c=collections.Counter();refs=set()
 for t in sorted(R):
  if D[a][0]==D[t][0]:continue
  k=classify(S[a],S[b],S[t])
  c[k,T[a]['order']==T[t]['order']]+=1
  if k!='-':print(k,t);refs.add(D[t][0])
 print(c,sum(c.values()),len(refs),flush=True)
