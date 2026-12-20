from collections import defaultdict, Counter
import gzip,sys,random
def pair(a,b):
 c,i,x,y,s=a;d,j,u,v,t=b
 return c==d and s==t and j-i==s and -30<=(u-y-1 if s==1 else x-v-1)<=150
assert pair(('a',1,5,50,1),('a',2,51,60,1))
assert pair(('a',2,51,60,-1),('a',1,5,50,-1))
for b in [('b',2,51,60,1),('a',3,51,60,1),('a',2,202,210,1),('a',2,51,60,-1),('a',0,1,4,1)]:assert not pair(('a',1,5,50,1),b)
print(sys.version,'pilot passed')
tax={r[0]:r[-1].split(';')[3] for r in (l.strip().split('\t') for l in open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')) if ';' in r[-1]}
hits=defaultdict(list)
for l in open('../P184/all.dom'):
 if l.startswith('#'):continue
 f=l.split()
 if 10*(int(f[16])-int(f[15])+1)>=7*int(f[5]):hits[f[0]].append((f[3][0],int(f[2])))
def genome(g):return g.split('::')[0]
def ct(g):return g.rsplit('_',1)[0]
kind={g:h[0][0] for g,h in hits.items() if len(set(x for x,n in h))==1}
small={g for g in kind if len(hits[g])==1 and hits[g][0][1]<=180}
contigs={ct(g) for g in kind if kind[g]=='T'}
calls=defaultdict(dict);pool=defaultdict(list)
with gzip.open('../P182/members.gz','rt') as stream:
 for l in stream:
  seq=next(stream).strip().rstrip('*')
  g=l[1:].split()[0];c=ct(g)
  if c not in contigs:continue
  i=int(g.split('_')[-1]);x,y,s=map(int,l.split(' # ')[1:4])
  assert i not in calls[c]
  calls[c][i]=(c,i,x,y,s)
  if 'partial=00' in l and len(seq)<=180 and not set(seq)-set('ACDEFGHIKLMNPQRSTVWY') and all(k!='T' for k,n in hits.get(g,[])):pool[c,s].append(i)
for c,m in calls.items():
 assert sorted(m)==list(range(1,len(m)+1)),c
 assert all(m[i][2]<=m[i+1][2] for i in range(1,len(m))),c
def summary(gs):
 gs=set(map(genome,gs));return len(gs),len(set(map(tax.get,gs)))
for group in [kind,small]:
 sets=[{genome(g) for g in group if kind[g]==k} for k in 'TR']
 both=sorted({tax[g] for g in set.intersection(*sets)}-{'o__'})
 print(Counter(kind[g] for g in group),list(map(len,sets)),len(set.intersection(*sets)),len(both),both[:2])
rows=[];wins=defaultdict(set)
for t in sorted(kind):
 if kind[t]!='T':continue
 c=ct(t);i=int(t.split('_')[-1]);a=calls[c][i]
 for j in [i-1,i+1]:
  if j not in calls[c]:continue
  r=c+'_'+str(j);b=calls[c][j]
  if t in small and pair(b,a):wins[c,b[-1]].add(j)
  if kind.get(r)!='R':continue
  direction='RT' if pair(b,a) else 'TR' if pair(a,b) else '-'
  rows.append((t,r,tax[genome(t)],a[-1]==b[-1],t in small and r in small,direction, max(a[2],b[2])-min(a[3],b[3])-1))
with open('pairs.tsv','w') as f:
 for row in rows:print(*row,sep='\t',file=f)
for subset in [rows,[a for a in rows if a[3]],[a for a in rows if a[4] and a[5]=='TR'],[a for a in rows if a[4] and a[5]=='RT']]:
 print(len(subset),len(set(a[0] for a in subset)),len(set(a[1] for a in subset)),summary(a[0] for a in subset),Counter(a[2] for a in subset))
held=set(both[2:])
obs=len({a[2] for a in subset}&held)
print('held observed',obs)
if obs<5:sys.exit()
rng=random.Random(186)
blocks=[]
for k,w in sorted(wins.items()):
 c,s=k;o=tax[genome(c)]
 if o not in held:continue
 p=sorted(pool[k]);n=sum(c+'_'+str(j) in small and kind[c+'_'+str(j)]=='R' for j in p)
 if n and w.intersection(p):blocks.append((o,p,w,n))
null=[len({o for o,p,w,n in blocks if w.intersection(rng.sample(p,n))}) for _ in range(9999)]
print(len(blocks),Counter(null),sum(null)/len(null),sorted(null)[249],sorted(null)[9749],(1+sum(i>=obs for i in null))/10000)
