import gzip,collections,csv
def records(path):
 with gzip.open(path,'rt') as f:
  for h in f:
   assert h.startswith('>')
   yield h.split()[0][1:],next(f).strip().rstrip('*')
w=dict(records('../P178/members.gz'))
g=collections.Counter()
for i,s in records('members.gz'):
 g[i.split('::')[0]]+=1
 if i in w:assert w.pop(i)==s
assert not w and set(g)==set(open('ids').read().split())
print(len(g),sum(g.values()),len(w))
