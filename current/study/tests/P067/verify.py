import gzip,statistics as st,itertools as it,collections as c
from fractions import Fraction
import re
ids=open('ids').read().split()
s={}
for l in gzip.open('seq/members.gz','rt'):
 if l.startswith('>'):
  i=l[1:].split()[0]
  if ';partial=00;' in l:s[i]=[round(1000*float(l.split('gc_cont=')[1])), '']
 elif i in s:s[i][1]+=l.strip().strip('*')
rows={}
for line in gzip.open('loci/bins.gz','rt'):
 r=line.rstrip().split('\t')
 rows[r[6]]=r
def pos(i):
 prefix,n=i.rsplit('_',1)
 return [prefix+'_'+str(int(n)+k) for k in (-1,1)]
b=c.defaultdict(list)
for i,(gc,seq) in s.items():
 r=rows[i]
 if 900<=len(seq)<=1200 and r[12:15]==['V','ko:K18138','ACR_tran'] and all(j in rows for j in pos(i)):b[r[0]].append(i)
def hit(i):
 return int(sorted(rows[j][11] for j in pos(i) if rows[j][5]==rows[i][5])==['COG0845','COG1538'])
expected=set(); tight=set()
for g,ii in b.items():
 for a,d in it.permutations(ii,2):
  if rows[a][7]!=ids[0] or rows[d][7]==ids[0]:continue
  x,y=s[a][1],s[d][1]
  if .95<=len(y)/len(x)<=1.05 and abs(s[a][0]-s[d][0])<=30:
   expected.add((a,d,hit(a),hit(d)))
   if not set(pos(a)+[a])&set(pos(d)+[d]) and sum(abs(x.count(k)/len(x)-y.count(k)/len(y)) for k in set(x+y))<=.1:tight.add((a,d))
obs=set();f=c.defaultdict(list)
for l in open('primary.tsv'):
 o,g,a,d,x,y=l.split()
 obs.add((a,d,int(x),int(y)));f[o,g,a].append(int(x)-int(y))
print(len(obs),len(expected),len(obs^expected),len(tight))
assert obs==expected and tight=={tuple(l.split()[2:4]) for l in open('strict.tsv')}
gs=c.defaultdict(list);os=c.defaultdict(list)
for (o,g,a),v in f.items():gs[o,g].append(st.mean(v))
for (o,g),v in gs.items():os[o].append(st.mean(v))
z=[st.mean(os[k]) for k in sorted(os)]
print(len(gs),len(os),st.mean([x for i,x in enumerate(z,1) if i%3]),st.mean(z[2::3]),st.mean(z))
print('leave one out',min(st.mean(z[:i]+z[i+1:]) for i in range(len(z))),max(st.mean(z[:i]+z[i+1:]) for i in range(len(z))))
print(c.Counter(rows[j][15] for i in {v for a,d,x,y in obs for v in (a,d)} for j in pos(i) if rows[j][11] in ('COG0845','COG1538')).most_common(5))
