import gzip,csv,collections
B,T=open('ids').read().split()
P='V13PRr1__single_SemiBin_60::V13PRr1_353643_46'
Q='V27PRr2__self_SemiBin_274::V27PRr2_461160_4'
G={r['g']:r for r in csv.DictReader(open('cases.csv')) if r['run']=='1'}
D={g:{} for g in G}
for l in gzip.open('bins.gz','rt'):
 r=l.rstrip('\n').split('\t');k=r[1],int(r[2])
 assert k not in D[r[0]] and r[7]!=B
 D[r[0]][k]=r
S,M,A='SBP_bac_11','BPD_transp_1','ABC_tran'
def ok(r,x,s,limit=None):
 return r[5]==s and set(r[14].split(','))&{S,M,A}=={x} and (not limit or 540<=int(r[4])-int(r[3])+1<=limit)
summary=collections.Counter()
for g,d in D.items():
 n=0
 for (c,i),p in d.items():
  s=p[5];j=1 if s=='+' else -1
  if not ok(p,M,s,1350) or not all((c,i+k*j) in d for k in range(-2,4)):continue
  b,q,a=[d[c,i+k*j] for k in (-1,1,2)]
  if not ok(q,M,s,1350) or not ok(a,A,s) or p[7]==q[7]:continue
  if p[7]==P:
   assert q[7]==Q and G[g]['upstream']==b[6] and G[g]['family']==b[7] and int(G[g]['binding'])==ok(b,S,s,1800)
   n+=1;summary['verified']+=1;summary['T']+=int(b[7]==T)
  elif P not in (b[7],q[7],a[7]):
   print(g,G[g]['order'],b[7],ok(b,S,s,1800))
   summary['other']+=1;summary['other with S']+=ok(b,S,s,1800)
 assert n==1
print(summary)
