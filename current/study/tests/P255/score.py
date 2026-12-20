import csv,collections,statistics,sys
from statistics import mean
def score(s,b,l):return int(s==b and 'adh_short' in l.split(','))
assert score(1,1,'adh_short') and not score(1,-1,'adh_short') and not score(-1,-1,'adh_short_C2')
R=list(csv.reader(open('flanks.tsv'),delimiter='\t'))
P=[{a for a,t,*r in R if t==k and r[-1]=='ok'} for k in 'FC']
paired=set.intersection(*P)
assert len(paired)>=20 and len({r[3] for r in R if r[0] in paired})>=10
labels=dict(x.split() for x in open('../P254/labels'))
print(sys.version,collections.Counter((r[1],r[-1]) for r in R))
A=[]
with open('scores.tsv','w') as out:
 for a,t,g,o,s,p,h,f,b,status in R:
  if status!='ok':continue
  l=labels.get(f,'-')
  y=score(s,b,l)
  z=int(s==b and l=='-')
  A.append((a,t,o,f,s==b,y,z,l))
  print(*A[-1],sep='\t',file=out)
for k,panel in [('F',P[0]),('F',paired),('C',paired)]:
 r=[i for i in A if i[1]==k and i[0] in panel]
 print(k,len(panel),len(r),len(set(i[2] for i in r)),collections.Counter((i[4],i[5],i[7]=='-') for i in r),collections.Counter(i[3] for i in r if i[5]),len(set(i[2] for i in r if i[5])))
for mode in ('base','C','F'):
 d=collections.defaultdict(list)
 for g in sorted(paired):
  u={'F':[],'C':[]}
  for a,t,o,f,s,y,z,l in A:
   if a==g:u[t].append(y+z*(t==mode));order=o
  d[order].append(mean(u['F'])-mean(u['C']))
 x=list(map(mean,d.values()))
 j=[mean(x[:i]+x[i+1:]) for i in range(len(x))]
 print(mode,dict(zip(d,x)),mean(x),sum(i>0 for i in x),min(j),max(j))
