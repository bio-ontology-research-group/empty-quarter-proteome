import sys,gzip,csv,collections
sys.path.insert(0,'../P055')
from cohort import B,P
S,M,A='SBP_bac_11','BPD_transp_1','ABC_tran'
def size(r):return int(r[4])-int(r[3])+1
def role(r):return {S,M,A}.intersection(r[14].split(','))
def classify(w,f):
 b,p,x,y=w[1:5]
 if not p or b[5]!=p[5] or (f and p[7]!=P) or (not f and p[7] in (B,P)):return 'noPair'
 if M not in role(p):return 'noM'
 if not x:return 'edge'
 if A in role(x):n=3
 elif M in role(x):
  if not y:return 'edge'
  if A not in role(y):return 'other'
  n=4
 else:return 'other'
 genes=w[1:n+1]
 if not w[0] or not w[n+1]:return 'edge'
 if any(r[5]!=b[5] for r in genes):return 'strand'
 if not f and any(r[7] in (B,P) for r in genes):return 'marker'
 if any(len(role(r))!=1 for r in genes):return 'mixed'
 if any(not 540<=size(r)<=1350 for r in genes[1:-1]):return 'size'
 if any(r[7] in ('','-') for r in genes[1:-1]):return 'unknown'
 if n==4 and p[7]==x[7]:return 'repeat'
 return n-3
def window(d,r):return [d.get((r[1],int(r[2])+i*(1 if r[5]=='+' else -1))) for i in range(-1,5)]
d={('a',i):['','a',str(i),'1','900','-','',str(i)]+['']*6+[s] for i,s in enumerate(['-',A,M,M,S,'-'])}
w=window(d,d['a',4])
assert classify(w,False)==1
w[3][5]='+'
assert classify(w,False)=='strand'
w[3][5]='-';w[3][7]=w[2][7]
assert classify(w,False)=='repeat'
w[3][14]=A
assert classify(w,False)==0
print('toy passed')
G={r['g']:r for r in csv.DictReader(open('../P055/results.csv')) if r['B']==r['P']==r['pair']=='1' and r['order'] and int(r['M'])*int(r['C'])}
assert len(G)==242
D={g:{} for g in G}
for line in gzip.open('../P055/bins.gz','rt'):
 if line.split('\t',1)[0] in G:
  r=line.rstrip('\n').split('\t');D[r[0]][r[1],int(r[2])]=r
out=csv.writer(open('cases.csv','w'));out.writerow('g order hq focal b p bl pl ko two'.split())
attr=collections.Counter();ok={}
for g,d in D.items():
 hits=set()
 for r in d.values():
  f=r[7]==B
  if S not in role(r):
   if f:attr['f','noS']+=1
   continue
  w=window(d,r);v=classify(w,f)
  if type(v)!=int:
   attr['f' if f else 'c',v]+=1;continue
  if 'pilot' in sys.argv:
   for s in w:print(s)
   print(v);quit()
  hits.add(f);p=w[2]
  out.writerow([g,G[g]['order'],G[g]['hq'],int(f),r[6],p[6],size(r),size(p),p[13],v])
 ok[g]=hits
print(attr)
m=[g for g in G if len(ok[g])==2]
print('focal, alternative, both, orders',sum(True in h for h in ok.values()),sum(False in h for h in ok.values()),len(m),len({G[g]['order'] for g in m}))
