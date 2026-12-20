from collections import defaultdict,Counter
d=defaultdict(set)
for l in open('all.hits'):
 g,n,p,*_=l.split()
 d[g].add(p)
print(Counter(tuple(sorted(d[g])) for g in open('ids2').read().split()))
def hit(g):return bool(d[g]&{'APH','Mak_N_cap'})
c=Counter()
for l in open('pairs.tsv'):
 g,o,n,h,m,f=l.rstrip('\n').split('\t')
 if int(m):
  a=list(map(hit,f.split(',')))
  c[hit(h),sum(a)/len(a)]+=1
print(c)
