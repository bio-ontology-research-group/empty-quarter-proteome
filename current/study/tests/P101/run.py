import csv,gzip,itertools,subprocess,sys,collections,statistics,Bio
from Bio import SeqIO
from pathlib import Path
from statistics import mean
print(sys.version,Bio.__version__)
def score(*seq):
 cols=[x for x in zip(*seq) if set(x)<=set('ACDEFGHIKLMNPQRSTVWY')]
 n=len(cols)
 if n<200:return
 a,b,c,d=zip(*cols)
 def identity(x,y):
  return sum(i==j for i,j in zip(x,y))/n
 def null(x,y):
  cy=collections.Counter(y)
  return sum(cy[i] for i in x)/n**2
 def contrast(f):
  return (f(a,c)+f(b,d)-f(a,d)-f(b,c))/2
 return n,identity(a,c),identity(b,d),identity(a,d),identity(b,c),contrast(identity),contrast(identity)-contrast(null)
x='AC'*100;y='CA'*100
assert score(x,x,x,x)[-2:]==(0,0) and score(x,y,x,y)[-2:]==(1,1) and score(x,y,y,x)[-1]==-1 and score(x,y,x,'-'*200)==None
meta={r['genome']:(r['order'],r['quality']=='True') for r in csv.DictReader(open('../P087/results.tsv'),delimiter='\t')}
near={};far={}
for g,k,h,l,a,b,d in map(str.split,open('../P088/paired')):
 if h=='1':near[g]=k
 if d=='1':
  assert g not in far
  far[g]=k
assert len(far)==21
orders=sorted({meta[g][0] for g in far})
assert len(orders)==10
seq={r.id:str(r.seq) for r in SeqIO.parse(gzip.open('../P088/seq/members.gz','rt'),'fasta') if 'partial=00;' in r.description}
Path('model').write_bytes(gzip.open('../../literature/P088/PF00128.gz').read())
def run(name,oo):
 gs=sorted(g for g in far if meta[g][0] in oo)
 with open(name+'.fa','w') as f:
  for g in gs:
   for k in near[g],far[g]:print('>'+k,seq[k][:480],sep='\n',file=f)
 subprocess.run(['hmmalign','--outformat','A2M','-o',name+'.a2m','model',name+'.fa'],check=True)
 aln={r.id:''.join(x for x in str(r.seq) if x=='-' or x.isupper()) for r in SeqIO.parse(name+'.a2m','fasta')}
 assert all(len(x)==449 for x in aln.values())
 vals=[]
 seen=set()
 with open(name+'.tsv','w') as f:
  print('g h order1 order2 pass sites ss ll sl ls diff adjusted'.replace(' ','\t'),file=f)
  for g,h in itertools.combinations(gs,2):
   o,p=sorted([meta[g][0],meta[h][0]])
   if o==p:continue
   v=score(*(aln[k][:300] for k in (near[g],far[g],near[h],far[h])))
   if v:
    seen.update([g,h])
    q=meta[g][1] and meta[h][1]
    vals.append(((o,p),q,v))
    print(g,h,o,p,int(q),*v,sep='\t',file=f)
 print(name,len(gs),len(seen),len(vals),'sites',min(v[0] for _,_,v in vals),max(v[0] for _,_,v in vals))
 def aggregate(skip=None,quality=False):
  groups=collections.defaultdict(list)
  for k,q,v in vals:
   if skip not in k and (not quality or q):groups[k].append(v)
  means={k:list(map(mean,zip(*vs))) for k,vs in groups.items()}
  if not skip:
   print('quality' if quality else 'total',len(set(itertools.chain(*means))),len(means),sum(v[-2]>0 for v in means.values()),list(map(mean,zip(*means.values()))))
   if not quality:
    with open(name+'.orders','w') as f:
     for k,v in sorted(means.items()):print(*k,len(groups[k]),*v,file=f)
  return mean(v[-2] for v in means.values())
 aggregate()
 if name=='full':
  aggregate(quality=True)
  print('omit',[(o,aggregate(o)) for o in oo])
run('training',orders[:-3])
if 'more' in sys.argv:
 run('held',orders[-3:])
 run('full',orders)
