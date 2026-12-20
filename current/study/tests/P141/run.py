import csv,sys,subprocess,math
from collections import defaultdict,Counter
from pathlib import Path
from Bio import SeqIO
from Bio.PDB import PDBParser
p=Path('../P036')
def read(fn):
 a=defaultdict(str); b=defaultdict(str);rf=''
 for l in open(fn):
  t=l.split()
  if l.startswith('#=GC RF'):rf+=t[-1]
  elif l.startswith('#=GR'):b[t[1]]+=t[-1]
  elif len(t)==2 and not l.startswith('#'):a[t[0]]+=t[1]
 return a,b,[i for i,c in enumerate(rf) if c=='x']
def pos(k,s,j):
 return int(k.split('/')[-1])+sum(c.isalpha() for c in s[:j])
a,b,x=read(p/'pilotex.sto')
assert len(a)==4 and all(not k.startswith('rev') for k in a)
def columns(nums):
 out=[]
 for k,s in a.items():
  n=list(map(int,(p/(k[:4]+'.num')).read_text().split()))
  for j in x:
   if s[j]=='S' and n[pos(k,s,j)-1] in nums:out.append(x.index(j)+1)
 return out
v=columns([77,236]); print(v)
assert len(v)==4 and len(set(v))==1 and len(columns([78,236]))<4
chain=PDBParser(QUIET=True).get_structure('',p/'5HXE.pdb')[0]['A']
for r,i in [(77,404),(236,402)]:
 d=chain[r]['OG']-next(t for t in chain if t.id[1]==i)['NA']
 print(r,i,d);assert d<3
c=v[0];lines=(p/'ex.hmm').read_text().splitlines(True)
for m in [47,48,51,c]:
 j=28+3*(m-1); t=lines[j].split();assert int(t[0])==m
 lines[j]=' '.join(t[:1]+lines[26].split()+t[21:])+'\n'
Path('blind.hmm').write_text(''.join(lines))
def score(name):
 with open(name+'.sto','w') as f:subprocess.run(['hmmalign','blind.hmm',p/(name+'.seg')],stdout=f,check=True)
 A,B,X=read(p/(name+'ex.sto'));D,E,Y=read(name+'.sto')
 for r in SeqIO.parse(p/(name+'.seg'),'fasta'):
  k=r.id; i,start=k.rsplit('/',1); j=X[c-1];h=Y[c-1]
  z=pos(k,A[k],j)
  valid=A[k][j].isupper() and D[k][h].isupper() and z==pos(k,D[k],h) and B[k][j] in '89*' and E[k][h] in '89*'
  if valid: assert A[k][j]==D[k][h]==r.seq[z-int(start)]
  yield i,int(start),z,A[k][j] if valid else '?',r.seq.count('S')/len(r)
for r in score('pilot'):print(r);assert r[3]=='S'
if len(sys.argv)==1:sys.exit()
rows=[r for r in csv.DictReader(open(p/'calls.tsv'),delimiter='\t') if r['pick']=='1' and r['rev']=='0']
domains=defaultdict(list)
for i,*r in score('all'):domains[i].append(r)
orders=defaultdict(dict)
with open('pairs.tsv','w') as f:
 print('order','family','gene','first','second','pair','expected',sep='\t',file=f)
 for r in rows:
  i=r['id'];u,w=sorted(domains[i]);s=u[2]+w[2];q=u[3]*w[3]
  assert r['complete']==r['mapped']=='1'
  orders[r['order']][r['label']]=(s,q)
  print(r['order'],r['label'],i,u[1],w[1],s,q,sep='\t',file=f)
assert len(rows)==82 and len(orders)==41 and all(len(o)==2 for o in orders.values())
pairs=[o['M32'][0]+o['M33'][0] for o in orders.values()]
print(Counter(pairs))
for j in range(4):print(j,Counter(s[j] for s in pairs))
n=pairs.count('SSSS');miss=sum('?' in s for s in pairs)
upper=sum(set(s)<=set('S?') for s in pairs)
print(n,upper,miss,max(0,n-1)/40,sum(o['M32'][1]*o['M33'][1] for o in orders.values())/41)
