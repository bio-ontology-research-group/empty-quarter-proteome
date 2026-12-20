from run import *
D=collections.defaultdict(list)
for l in gzip.open('bins.gz','rt'):
 r=l.rstrip().split('\t')
 assert r[7]!=F
 D[r[0]].append(r)
assert set(D)==set(open('ids').read().split())
def length(r):return int(r[4])-int(r[3])+1
def key(r,i=0):return r[1],int(r[2])+i
K=collections.Counter()
with open('matched','w') as out:
 for g,R in D.items():
  genes={key(r) for r in R}
  assert len(genes)==len(R)
  def valid(r):return all(key(r,i) in genes for i in [-1,1])
  m=[r for r in R if r[7]==M]
  assert m
  K['all']+=1
  if len(m)!=1:continue
  K['single']+=1
  x=m[0]
  if x[14]!='adh_short' or not valid(x):continue
  K['Mvalid']+=1
  if not any(a.get(r[7])=='A' and match(r[14]) for r in R):continue
  K['target']+=1
  b=[r for r in R if a.get(r[7])=='B' and r[14]=='adh_short' and valid(r) and abs(length(r)-length(x))*5<=length(x)]
  if not b:continue
  y=min(b,key=lambda r:(abs(length(r)-length(x)),r[6]))
  print(g,x[6],y[6],file=out)
print(K)
S={l.split()[0] for l in open('matched')}
o=[r['canonical_gtdb_r232_classification'].split(';')[3][3:] for r in csv.DictReader(open(d+'taxonomy_r232.tsv'),delimiter='\t') if r['genome'] in S]
for c in [0,1]:
 u=[s for s in o if hashlib.sha256(s.encode()).digest()[-1]%2==c]
 print(len(u),len(set(u)))
