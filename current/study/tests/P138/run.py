import csv,collections as c,statistics as st,sys
D='../P036/'
def table(path):
 return csv.DictReader(open(path),delimiter='\t')
def parse(path):
 a=c.defaultdict(str);p=c.defaultdict(str);rf=''
 for l in open(D+path+'.sto'):
  t=l.split()
  if not t:continue
  if t[0]=='#=GC' and t[1]=='RF':rf+=t[2]
  elif t[0]=='#=GR':p[t[1]]+=t[3]
  elif len(t)==2 and not l.startswith('#'):
   a[t[0]]+=t[1]
 out=c.defaultdict(list)
 for k,s in a.items():
  g,start=k.rsplit('/',1);i=int(start)-1;j=0;m={}
  for x,y,z in zip(s,p[k],rf,strict=True):
   i+=x.isalpha();j+=z=='x'
   if z=='x' and x.isupper() and y in '89*':m[j]=(i,x)
  assert j==151
  out[g].append((int(start),m))
 return {g:[x for _,x in sorted(v)] for g,v in out.items()}
def eligible(ms):
 return sorted(set.intersection(*map(set,ms))-set(range(46,52)))
def score(ms,idx):
 def calc(a,b):
  x,y=([r[i][1] for i in idx] for r in (a,b))
  n=len(idx)
  return sum(i==j for i,j in zip(x,y))/n,sum(v*c.Counter(y)[k] for k,v in c.Counter(x).items())/n**2
 a,b,u,v=ms
 x,e=calc(a,u);y,f=calc(b,v)
 return x,y,y-x,y-x-f+e
m={i:(i,'A') for i in range(1,107)}
q=[m.copy() for i in range(4)]
q[0][51]=(51,'E')
assert score(q,eligible(q))==(1,1,0,0)
q[0][52]=(52,'C')
assert abs(score(q,eligible(q))[2]-.01)<1e-8
for r in parse('pilotmask')['5HXE']:
 assert ''.join(r[j][1] for j in range(46,52))=='GTSLPE'
print('controls pass',sys.version)
a,b=map(parse,['allex','allmask'])
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[2:4] for r in table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
bins=c.defaultdict(list)
for r in table(D+'calls.tsv'):
 if r['rev']=='0' and r['complete']=='1':bins[r['id'].split('::')[0]].append((r['label'],r['id'],r['mapped']))
pairs=[]
for g,v in sorted(bins.items()):
 if sorted(x[0] for x in v)!=['M32','M33']:continue
 assert all(x[2]=='1' for x in v)
 ms=[]
 for _,i,_ in sorted(v):
  for s,t in zip(a[i],b[i],strict=True):
   ms.append({k:x for k,x in s.items() if t.get(k)==x})
 assert len(ms)==4
 pairs.append((g,ms,eligible(ms)))
print('bins',len(pairs),st.median(len(k) for _,_,k in pairs))
assert len(pairs)==61
use=[(g,m,k) for g,m,k in pairs if len(k)>=60 and tax[g][1]!='o__']
print('eligible',len(use),len(set(tax[g][1] for g,m,k in use)))
if len(use)<49 or len(set(tax[g][1] for g,m,k in use))<18: sys.exit('STOP coverage')
g,m,k=use[0]
print(g,len(k),score(m,k))
for r in m:print(''.join(r[j][1] for j in k))
if len(sys.argv)==1:quit()
orders=c.defaultdict(list);classes={}
with open('bins.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow('bin class order states first second delta adjusted'.split())
 for g,m,k in use:
  cl,o=tax[g];classes[o]=cl
  v=score(m,k);orders[o].append(v);w.writerow([g,cl,o,len(k),*v])
means={o:list(map(st.mean,zip(*vs))) for o,vs in orders.items()}
print('mean',list(map(st.mean,zip(*means.values()))),'positive',sum(x[2]>0 for x in means.values()))
for labels in [{o:o for o in means},classes]:
 vals=[st.mean(x[2] for o,x in means.items() if labels[o]!=z) for z in set(labels.values())]
 print('omit',len(vals),min(vals),max(vals))
