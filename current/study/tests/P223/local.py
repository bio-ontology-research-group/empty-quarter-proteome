import gzip,collections,sys
print(sys.version)
a=set('MR_MLE_N MR_MLE_C'.split())
b=set('TPP_enzyme_N TPP_enzyme_M TPP_enzyme_C'.split())
def score(s):
 return len(s&a),len(s&b)
assert score(a)==(2,0) and score(b)==(0,3) and score(a|b|{'other'})==(2,3)
c=collections.Counter()
g=collections.defaultdict(set)
with open('mixed','w') as f:
 for l in gzip.open('../P221/bins.gz','rt'):
  r=l.rstrip('\n').split('\t')
  assert len(r)==16
  k=score(set(r[14].split(',')))
  c[k]+=1
  g[k].add(r[0])
  if all(k):f.write(l)
print(sum(c.values()),len(set.union(*g.values())))
for k in sorted(c):print(k,c[k],len(g[k]))
