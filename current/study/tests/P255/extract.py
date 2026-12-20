import gzip,csv,collections
from pathlib import Path
base=Path('../../../analysis')
raw=base/'revision/order/raw'
def nxt(g,s):
 p,i=g.rsplit('_',1)
 return p+'_'+str(int(i)+int(s))
assert nxt('g_3',1)=='g_4' and nxt('g_2',-1)=='g_1'
def gen(k):return k.split('::')[0]
R=list(csv.reader(open('../P254/rows.tsv'),delimiter='\t'))[1:]
C=list(csv.reader(open('../P254/controls.tsv'),delimiter='\t'))
seen={r[3] for r in R+C}
F={gen(g):(g,o,s,p) for g,o,s,p,*rest in R if rest[-2:]==['test','1']}
assert len(F)==62
W=[(a,'F',*r) for a,r in F.items()]+[(gen(g),'C',g,F[gen(g)][1],s,p) for g,f,s,p,*rest in C if gen(g) in F and rest[-2]=='test']
short={r['gene'] for r in csv.DictReader(gzip.open(base/'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t')}
want={k.encode() for a,t,g,o,s,p in W for k in (g,p,nxt(g,s))}
B=gzip.open(raw/'strand.gz','rb').read()
D={}
for line,b in zip(gzip.open(raw/'cluster.gz'),B,strict=True):
 f,k=line.split()
 if k in want:
  assert k.decode() not in D
  D[k.decode()]=(f.decode(),'1' if b==49 else '-1')
E=collections.defaultdict(dict)
with open('flanks.tsv','w') as out:
 for a,t,g,o,s,p in W:
  h=nxt(g,s)
  assert D[g][1]==s and p in D
  j,_,u,v=F[a]
  assert t=='F' or {p,g,h}.isdisjoint({v,j,nxt(j,u)})
  f,b=D.get(h,('-',0))
  status='edge' if not b else 'seen' if h in seen or {g,h}&short else 'ok'
  if status=='ok':E[a][t]=o
  print(a,t,g,o,s,p,h,f,b,status,sep='\t',file=out)
A=[x['F'] for x in E.values() if len(x)==2]
print(len(A),collections.Counter(A))
assert len(A)>=20 and len(set(A))>=10
