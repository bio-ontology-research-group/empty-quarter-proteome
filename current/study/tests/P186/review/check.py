from collections import defaultdict, Counter
import gzip,sys
print(sys.version)
tax={}
for line in open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'):
 f=line.strip().split('\t')
 if ';o__' in f[-1]: tax[f[0]]=f[-1].split(';o__')[1].split(';')[0]
hits=defaultdict(list)
length={}
for line in open('../../P184/all.dom'):
 if line.startswith('#'):continue
 k,_,n,t,_,m,*_=line.split()
 a,b=map(int,line.split()[15:17])
 if 10*(b-a+1)>=7*int(m):
  hits[k].append(t[0])
  length[k]=int(n)
single={k:v[0] for k,v in hits.items() if len(set(v))==1}
compact={k:v for k,v in single.items() if len(hits[k])==1 and length[k]<=180}
def genome(k):return k.split('::')[0]
def order(k):return tax[genome(k)]
def counts(d):
 both=[]
 for t in 'RT':
  keys=[k for k in d if d[k]==t]
  both.append(set(map(genome,keys)))
  print(t,len(keys),len(both[-1]))
 g=set.intersection(*both)
 o=sorted({tax[x] for x in g}-{''})
 print('both genomes, named orders, first two',len(g),len(o),o[:2])
 return o[:2]
def pairs(calls,d):
 for i in sorted(calls):
  if i+1 not in calls:continue
  x,a,b,s=calls[i]
  y,c,e,r=calls[i+1]
  assert a<c and b<e
  if {d.get(x),d.get(y)}=={'T','R'}:
   yield (x,y,(d[x]+d[y])[::s] if r==s else 'opposite',c-b-1)
mock={1:('r',1,21,1),2:('t',22,42,1)}
labels={'r':'R','t':'T'}
assert list(pairs(mock,labels))==[('r','t','RT',0)]
assert not list(pairs({1:mock[1],3:mock[2]},labels))
assert next(pairs({1:('t',1,21,-1),2:('r',22,42,-1)},labels))[2]=='RT'
counts(single)
disc=counts(compact)
cts={k.rsplit('_',1)[0]:{} for k in single}
seen=set()
for line in gzip.open('../../P182/members.gz','rb'):
 if not line.startswith(b'>'):continue
 k=line[1:].split(None,1)[0].decode()
 contig,i=k.rsplit('_',1)
 if contig in cts:
  _,a,b,s,_=line.split(b' # ',4)
  assert int(i) not in cts[contig]
  cts[contig][int(i)]=(k,int(a),int(b),int(s))
  if k in single:
   seen.add(k)
   assert b'partial=00' in line
   assert int(b)-int(a)+1==3*(length[k]+1)
assert seen==set(single)
assert all(len(c)==max(c) and min(c)==1 for c in cts.values())
print('contigs checked',len(cts))
allpairs=[p for calls in cts.values() for p in pairs(calls,single)]
def summary(ps):
 print(len(ps),Counter(p[2] for p in ps),len({k for p in ps for k in p[:2]}),len({genome(p[0]) for p in ps}),Counter(order(p[0]) for p in ps))
summary(allpairs)
summary([p for p in allpairs if p[2]!='opposite'])
eligible=[p for p in allpairs if p[2]!='opposite' and p[0] in compact and p[1] in compact and -30<=p[3]<=150]
summary(eligible)
for t in ['RT','TR']:
 summary([p for p in eligible if p[2]==t])
 summary([p for p in eligible if p[2]==t and order(p[0]) and order(p[0]) not in disc])
for p in eligible:print(order(p[0]),*p,sep='\t')
