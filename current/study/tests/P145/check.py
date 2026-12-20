import gzip,csv,collections
a={r['gene']:r for r in csv.DictReader(open('genes.tsv'),delimiter='\t')}
w=list(csv.DictReader(open('../P040/windows'),delimiter='\t'))
focal={r['gene'] for r in w if r['offset']=='0' and 'ko:K06720' in r['ko'].split(',')}
g={x.split('::')[0] for x in focal}
assert len(g)==637
z=collections.defaultdict(list)
for l in gzip.open('../P041/bins.gz','rt'):
 r=l.split('\t')
 if r[0] in g:z[r[0],r[1]].append((int(r[3]),r[6],r[13].split(',')))
seen=set()
for v in z.values():
 v.sort()
 for i,(_,gene,k) in enumerate(v):
  if 'ko:K10674' not in k:continue
  t=v[max(0,i-5):i+6]
  assert int(a[gene]['hit'])==any(x in focal for _,x,_ in t)
  assert int(a[gene]['clear'])==(len(t)==11 and all('ko:K06720' not in y for _,_,y in t))
  seen.add(gene)
assert set(a)==seen
print(len(seen))
b={r['genome'] for r in a.values() if int(r['hit'])}
for s in (True,False):
 v=[r for r in a.values() if (r['genome'] in b)==s and not int(r['hit'])]
 print(s,len(v),len(set(r['genome'] for r in v)),sum(int(r['clear']) for r in v))
