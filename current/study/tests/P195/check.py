from collections import defaultdict,Counter
def positions(s):
 return [i for i in range(3,40) if s[i]=='C' and s[i-1] in 'ASG' and s[i-2] in 'VITSA' and s[i-3] in 'VIL']
def cuts(path):
 d={}
 for line in open(path):
  a,_,kind,first,end,*_=line.split()
  if kind=='Chain': d[a]=int(first)-1
 return d
n,p=cuts('ref.gramn'),cuts('ref.gramp')
f=iter(open('../P116/ref.fa').read().splitlines())
groups=defaultdict(list)
for h,s,t in zip(f,f,f):
 i,g,c,k=h[1:].split('|')
 if i not in n:continue
 assert i in p
 if min(n[i],p[i])<=0:continue
 candidates=[x for x in positions(s) if x in range(n[i]-3,n[i]+4) or x in range(p[i]-3,p[i]+4)]
 if c=='LIPO': candidates=[x for x in candidates if t[:x]=='L'*x and t[x]!='L']
 groups[k,g,sum(s[:25].count(aa) for aa in 'AVILMFWY'),c].append((i,int(bool(candidates))))
pairs=set()
for (k,g,m,c),values in groups.items():
 if c=='SP':
  for (i,u),(j,v) in zip(sorted(groups.get((k,g,m,'LIPO'),[])),sorted(values)):
   pairs.add(f'{k} {g} {m} {i} {u} {j} {v}')
assert pairs==set(' '.join(l.split()) for l in open('pairs.tsv'))
for b in (False,True):
 a=[l.split() for l in pairs if (l[0]=='4')==b]
 print(len(a),sum(int(r[4]) for r in a),sum(int(r[6]) for r in a))
counts=Counter()
f=iter(open('../P116/ref.fa').read().splitlines())
selected={x.split()[3] for x in pairs}
for h,s,t in zip(f,f,f):
 i=h[1:].split('|')[0]
 if i in selected:
  j=t.rfind('L')+1
  assert t[:j]=='L'*j and s[j]=='C'
  counts['no consensus' if j not in positions(s) else ('too far' if min(abs(n[i]-j),abs(p[i]-j))>3 else 'pass')]+=1
print(counts)
