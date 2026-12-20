import gzip,csv,re,subprocess,shutil
from collections import defaultdict, Counter
from statistics import mean
from Bio.SeqIO.FastaIO import SimpleFastaParser
def read(p):return {r['genome']:r for r in csv.DictReader(open('../../'+p),delimiter='\t')}
f=read('P235/counts.tsv')
n=read('P237/results.tsv')
M='58Sr1__single_SemiBin_123::58Sr1_980504_63'
t=defaultdict(dict)
for s in gzip.open('../calls.gz','rt'):
 r=s.strip('\n').split('\t')
 b,c,i=r[:3]
 assert int(i) not in t[b,c]
 t[b,c][int(i)]=r
assert {b for b,c in t}==set(n)
def gap(left,right):
 if left[5]=='-' and right[5]=='+': return int(right[3])-int(left[4])-1
assert gap([None]*4+[10,'-'],[None]*3+[21,None,'+'])==10
assert gap([None]*4+[10,'+'],[None]*3+[21,None,'-'])==None
pairs=defaultdict(list)
focus={}
for (b,c),d in t.items():
 for i,l in d.items():
  if i+1 not in d:continue
  r=d[i+1]
  g=gap(l,r)
  if g==None:continue
  for j,a,z in [(i,l,r),(i+1,r,l)]:
   if not set(range(j-2,j+3)).issubset(d):continue
   if a[7]==M:
    assert a[6]==f[b]['gene'] and z[6]==n[b]['gene'] and b not in focus
    focus[b]=(a,z,g)
   elif re.search('oxidase|reductase|dehydrogenase',a[10],re.I):
    pairs[b].append((a,z,g))
assert focus.keys()==n.keys()
want={y[6] for p in list(focus.values())+sum(pairs.values(),[]) for y in p[:2]}
seq={}
for h,v in SimpleFastaParser(gzip.open('../members.gz','rt')):
 x=h.split()[0]
 if x in want and 'partial=00' in h and re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',v):
  assert x not in seq
  seq[x]=v
def ok(x):return x[6] in seq and int(x[4])-int(x[3])+1==3*(len(seq[x[6]])+1)
def charge(v):return sum(v.count(x) for x in 'DEKR')/len(v)
mat=defaultdict(list)
diag=defaultdict(list)
for b,(a,z,g) in focus.items():
 assert ok(a) and ok(z)
 for p,q,k in pairs[b]:
  if {p[6],q[6]}&{a[6],z[6]} or not ok(p) or not ok(q):continue
  if abs(k-g)>100 or not 0.5<=len(seq[p[6]])/len(seq[a[6]])<=2:continue
  mat[b].append((p,q))
  u,v=seq[q[6]],seq[z[6]]
  if .75<=len(u)/len(v)<=1.25 and abs(charge(u)-charge(v))<=.05:diag[b].append((p,q))
print('matched',len(mat),sum(map(len,mat.values())))
assert len(mat)>=30 and len({f[b]['order'] for b in mat})>=10
shutil.copyfile('../../P237/profile','profile')
subprocess.run(['hmmpress','-f','profile'],check=True,stdout=subprocess.DEVNULL)
def scan(seqs):
 with open('test.fa','w') as out:
  for x,s in seqs.items():print('>'+x,s,sep='\n',file=out)
 subprocess.run(['hmmscan','--cpu','1','--cut_ga','--domtblout','dom','profile','test.fa'],check=True,stdout=subprocess.DEVNULL)
 return {r[3] for l in open('dom') if not l.startswith('#') for r in [l.split()] if int(r[16])-int(r[15])>=63}
v=seq[open('../../P236/labels.tsv').readline().split()[0]]
assert scan({'p':v,'n':v[::-1]})=={'p'}
nei={q[6]:q[7] for rows in mat.values() for _,q in rows}|{z[6]:z[7] for a,z,g in focus.values()}
hit=scan({x:seq[x] for x in nei})
with open('matched.tsv','w') as out:
 for b in n:
  for p,q in [focus[b][:2]]+mat.get(b,[]):print(b,p[6],q[6],int(q[6] in hit),sep='\t',file=out)
def report(m,drop=None,bound=None):
 def h(x):return int(x[6] in hit and x[7]!=drop)
 o=defaultdict(list)
 x=[];y=[]
 for b in (m if bound is None else n):
  a=h(focus[b][1])
  d=[h(q) for _,q in m.get(b,[])]
  x.append(a);y.extend(d)
  o[f[b]['order']].append((a,mean(d) if d else bound))
 rates={k:[mean(r) for r in zip(*v)] for k,v in o.items()}
 delta={k:a-z for k,(a,z) in rates.items()}
 if drop or bound!=None:return mean(delta.values())
 print('bins and orders',len(m),len(o),'raw',sum(x),len(x),sum(y),len(y),'means',tuple(map(mean,zip(*rates.values()))),'difference',mean(delta.values()),'sign',Counter((i>0)-(i<0) for i in delta.values()))
 loo=[mean(x for j,x in delta.items() if j!=k) for k in delta] if len(o)>1 else [None]
 print('loo',min(loo),max(loo))
report(mat)
for state in ['True','False']:report({b:v for b,v in mat.items() if n[b]['held']==state})
if diag:report(diag)
print('bounds',report(mat,bound=1),report(mat,bound=0))
print('omissions',sorted((report(mat,drop=k),k) for k in {nei[x] for x in hit}))
