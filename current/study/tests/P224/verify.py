from statistics import mean
import csv,math,collections
def read(path):
 d=collections.defaultdict(str)
 for line in open(path):
  if line.strip() and not line.startswith(('#','/')):
   k,v=line.split();d[k]+=v.replace('.','')
 return d
r=read('ref.sto');contacts=[]
for k,start,lig in [('3AB8',2,'510'),('2JAX',10,'1296')]:
 rows=[l.split() for l in open('../../literature/P224/'+k+'.cif') if l.startswith(('ATOM ','HETATM ')) and l.split()[18]=='A' and l.split()[2]!='H']
 def xyz(t):return list(map(float,t[10:13]))
 atp=[xyz(t) for t in rows if t[5]=='ATP' and t[16]==lig]
 assert len(atp)==31
 ids={int(t[8]) for t in rows if t[0]=='ATOM' and min(math.dist(xyz(t),p) for p in atp)<=4.5}
 i=start-1;j=0;c=set()
 for x in r[k]:
  i+=x!='-';j+=not x.islower()
  if x.isupper() and i in ids:c.add(j)
 contacts.append(c)
print(contacts)
def cols(x):return {j:a for j,a in enumerate(''.join(i for i in x if not i.islower()),1) if a!='-'}
m={k:cols(v) for k,v in (r|read('a.sto')).items()}
C=set.intersection(*contacts);B=(m['3AB8'].keys()&m['2JAX'].keys())-set.union(*contacts)
assert (len(C),len(B))==(19,104)
def diff(x,y):
 def delta(S):
  t=S&m[x].keys()&m[y].keys()
  if len(t)*4<len(S)*3:raise ValueError
  return mean((m[x][i]==m[z][i])-(m[y][i]==m[z][i]) for i in t for z in ['3AB8','2JAX'])
 return delta(C)-delta(B)
print(diff('1MJH','1JMV'))
for label in ['order','family']:
 g=collections.defaultdict(list)
 for row in csv.DictReader(open('results.tsv'),delimiter='\t'):
  try:v=diff(row['target'],row['control'])
  except ValueError:assert not row['diff'];continue
  assert abs(v-float(row['diff']))<1e-10
  g[row[label]].append(v)
 print(label,[len(x) for x in g.values()],mean(map(mean,g.values())))
