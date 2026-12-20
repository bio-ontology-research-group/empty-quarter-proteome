import csv,collections
def count(rows):
 a=collections.defaultdict(set)
 for r in rows:
  if r['group']=='rows' and r['family']=='F31Dr2__self_SemiBin_169::F31Dr2_574798_2' and r['pair']=='1' and r['intact']=='1':
   a[r['order']].add(r['gene'].split('::')[0])
 return {k:len(v) for k,v in sorted(a.items())}
rows=list(csv.DictReader(open('tests/P258/calls.tsv'),delimiter='\t'))
r=rows[0]
assert list(count([r,r,dict(r,gene='other',intact='0')]).values())==[1]
a=count(rows)
print(a,sum(a.values()),sum(v>=4 for v in a.values()))
