from run import *
R=list(csv.DictReader(open('../P210/loci'),delimiter='\t'))
fgenes={r['gene'] for r in R if r['focal_family']==F and r['offset']=='0'}
m=[r for r in R if r['focal_family']==M and abs(int(r['offset']))==1]
assert all((r['gene'] in fgenes)==(r['family']==F) for r in m)
for s in [m,[r for r in m if r['genome'] in L]]:
 print('edges, available annotations',len(s),sum(r['pfam']!='-' for r in s))
 for x in [lambda r:r['family']==F,lambda r:match(r['pfam']),lambda r:r['family'] in a and a[r['family']]=='A',lambda r:match(r['pfam']) and r['family']!=F]:
  v=[r for r in s if x(r)]
  print(len(v),len(set(r['genome'] for r in v)),collections.Counter(r['family'] for r in v).most_common(4))
 print(collections.Counter((a.get(r['family'],'other'),match(r['pfam'])) for r in s))
 print(collections.Counter(r['pfam'] for r in s if r['family']==F))
