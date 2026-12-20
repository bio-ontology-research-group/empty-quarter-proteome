from Bio import AlignIO,SeqIO
import csv,gzip,edlib,sys,importlib.metadata as md
from collections import Counter,defaultdict
print(sys.version,md.version('biopython'),md.version('edlib'))
p='../P036/'
R={r['id']:r for r in csv.DictReader(open(p+'calls.tsv'),delimiter='\t') if r['rev']=='0'}
T=next(i for i in R if i.endswith('369799_3'))
o=lambda i:R[i]['order']
f=lambda i:R[i]['label']
F=['M32','M33']
C=[i for i in R if R[i]['pick']=='1' and o(i)!=o(T)]
O=set(map(o,C))
assert len(O)>=30 and Counter((o(i),f(i)) for i in C)==Counter((a,b) for a in O for b in F)
S={}
for s in SeqIO.parse(gzip.open(p+'members.gz','rt'),'fasta'):
 if s.id==s.description:g=s.id
 elif s.id in C+[T]:
  i=s.id
  assert open(p+'ids').read().split().index(g)==F.index(f(i)) and 'partial=00;' in s.description
  S[i]=str(s.seq).removesuffix('*')
  for x in R[i]['sites'].split(','):
   a=int(x[:-5])-1
   assert S[i][a:a+5]==x[-5:]
def sim(a,b):
 return (sum(x==y and x!='-' for x,y in zip(a,b)),sum('-' not in (x,y) for x,y in zip(a,b)))
assert sim('ABC-','CBA-')==(1,3) and sim('ABC-','ABC-')==(3,3)
D={}
for m in ['ex','mask']:
 a=AlignIO.read(p+'all'+m+'.sto','stockholm')
 ix=[j for j,x in enumerate(a.column_annotations['reference_annotation']) if x=='x']
 assert len(ix)==151
 d=defaultdict(list)
 for r in a:
  i,start=r.id.rsplit('/',1)
  if i not in S:continue
  t=''.join(str(r.seq[j]) for j in ix)
  d[i].append((int(start),t[:46]+t[51:],t[46:51]))
 for i in S:
  d[i].sort()
  assert [x[2] for x in d[i]]==[x[-5:] for x in R[i]['sites'].split(',')]
 for k in range(2):D[m+str(k+1)]={i:d[i][k][1] for i in S}
print('pilot',C[0],sim(D['ex1'][C[0]],D['ex1'][C[0]]))
def score(i,m,omit=None):
 def pair(j):
  if m in D:return sim(D[m][i],D[m][j])
  x,y=S[i],S[j]
  if m=='length':return -abs(len(x)-len(y)),999
  if m=='edit':return -edlib.align(x,y)['editDistance']/max(len(x),len(y)),999
  a,b=Counter(x),Counter(y)
  return -sum(abs(a[t]/len(x)-b[t]/len(y)) for t in sorted(a.keys()|b.keys())),999
 vals=[]
 for family in F:
  v=[pair(j) for j in C if o(j) not in (o(i),omit) and f(j)==family]
  best=max(v)[0]
  vals.extend([best,min(b for a,b in v if a==best)])
 a,u,b,v=vals
 pred='?' if min(u,v)<90 or abs(a-b)<(5 if m in D else 1e-12) else F[int(b>a)]
 return [i,f(i),m,pred,*vals]
rows=[];passed=True
for m in list(D)+['edit','length','freq']:
 for family in F:
  sub=[score(i,m) for i in C if f(i)==family]
  cnt=Counter(r[3] for r in sub)
  print(m,family,cnt)
  if m in D and cnt[family]<.85*len(O):passed=False
  rows.extend(sub)
with open('controls.tsv','w') as h:csv.writer(h,delimiter='\t').writerows(rows)
assert passed
if 'target' in sys.argv:
 for m in list(D)+['edit','length','freq']:
  print(score(T,m))
  if m in D:
   sub=[score(T,m,a) for a in sorted(O)]
   print(Counter(r[3] for r in sub),min(r[6]-r[4] for r in sub),max(r[6]-r[4] for r in sub))
