import gzip,re,collections
f={x.split()[1] for x in open('../P045/ids')}
h={r[1] for l in open('../P045/hits.tsv') if float((r:=l.split())[2])>=40 and int(r[3])>=50}
z={}
with gzip.open('../P045/members.gz','rt') as file:
 for header in file:
  seq=next(file).strip()
  g=header[1:].split()[0]
  if g not in f|h or 'partial=00' not in header:continue
  matches=re.findall('C..C.{11}(.).{5}C..C(.)',seq)
  if matches:
   assert len(matches)==1
   z[g]=matches[0]
assert set(z)=={l.split()[0] for l in list(open('results.tsv'))[1:]}
for s in (f,h-f):
 q=z.keys()&s
 print(len(q),collections.Counter(z[i] for i in sorted(q)))
b=lambda i:i.split('::')[0]
bins={b(i) for i in z if i in f}&{b(i) for i in z if i not in f}
print(len(bins),sum(b(i) in bins for i in z if i in f))
