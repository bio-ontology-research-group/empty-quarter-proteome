from domains import profiles
import gzip,collections,platform
print(platform.python_version())
dual,anyhit=profiles('pool')
tax=dict(map(str.split,open('taxonomy')))
bins={i.split('::')[0] for i in dual}
print('raw',len(dual),len(bins))
seq={}
with gzip.open('members.gz','rt') as f:
 for h in f:
  i=h[1:].strip(); s=next(f).strip()
  if i.split('::')[0] in bins:
   assert i not in seq
   seq[i]=s
def count(s):return sum(s.count(c) for c in "DEKR")
def similar(i,j):
 a,b=seq[i],seq[j]
 return .75<=len(b)/len(a)<=1.25 and 20*abs(count(a)*len(b)-count(b)*len(a))<=len(a)*len(b)
d=collections.defaultdict(list)
with gzip.open('candidates.gz','rt') as f:
 for line in f:
  i,j,af,nf,g,l,m=line.split()
  if i in seq and j in seq and int(l)==3*(len(seq[i])+1) and int(m)==3*(len(seq[j])+1):
   d[i.split('::')[0]].append((i,j,af,int(g)))
import csv
rows=[r for k in [-1,0,1] for r in csv.DictReader(open('../P046/'+str(k)+'.tsv'),delimiter='\t')]
ids={r['gene'] for r in rows}
assert ids=={l.split()[1] for l in open('../P046/ids')}
meta={r['genome']:(int(r['copies']),r['flag']) for r in rows}
assert set(open('exclude').read().split())==tax.keys()
F='58Sr1__single_SemiBin_123::58Sr1_980504_63'
a=set();c=set();pairs=[]
for b,u in d.items():
 v=[r for r in u if r[0] in dual]
 assert all((r[0] in ids)==(r[2]==F) for r in v)
 for i,j,af,g in v:
  if i not in ids:
   c.add(b);continue
  a.add(b)
  for k,h,cf,t in v:
   if k in ids or {i,j}&{k,h}:continue
   pairs.append((b,tax[b],*meta[b],i,j,k,h,g,t,int(abs(g-t)<=100 and similar(i,k)),int(similar(j,h))))
print('focal bins',len(a),'other bins',len(c),'both',len(a&c))
with open('coverage.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow('bin order copies flag focal near alt other gap1 gap2 matched diag'.split());w.writerows(pairs)
for criterion in [0,1]:
 v=[r for r in pairs if r[-2]>=criterion]
 print('matched required',criterion)
 for group in [v,[r for r in v if r[2]==1],[r for r in v if r[2]>1],[r for r in v if r[3]=='False']]:
  print(len(group),len({r[0] for r in group}),collections.Counter(dict((r[0],r[1]) for r in group).values()))
