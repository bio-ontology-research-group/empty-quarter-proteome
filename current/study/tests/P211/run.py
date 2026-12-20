import csv,re,collections as C
def read(p):return csv.DictReader(open(p),delimiter='\t')
T={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in read('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
P=C.defaultdict(set)
for tag,g,*_ in csv.reader(open('../P210/calls.tsv'),delimiter='\t'):P[tag].add(g)
W=C.defaultdict(lambda:C.defaultdict(set))
for r in read('../P210/loci'):
 g=r['genome']
 k=r['focal_family'].split('::')[1][:3]
 W[g][k,r['contig'],int(r['focal_index'])].add(int(r['offset']))
def call(w):
 if sorted(x[0] for x in w)!=['F27','F33','V30']:return 'copy'
 (a,c,f),(b,h,r),m=sorted(w)
 assert c==h and abs(f-r)==1
 if not set(range(-2,3))<=w[m]:return 'end'
 if m[1]!=c:return 'split'
 if m[2]==2*f-r:return 'downstream'
 return 'separate' if min(abs(m[2]-x) for x in [r,f])>1 else 'other'
for d in [-1,1]:
 w={('F27','c',6):set(),('F33','c',6-d):set()}
 for c,i,n,expected in [('c',6+d,3,'downstream'),('c',6+3*d,3,'separate'),('b',6+d,3,'split'),('c',6+d,2,'end')]:
  assert call({**w,('V30',c,i):set(range(-2,n))})==expected
counts=C.Counter()
A=C.defaultdict(set)
with open('summary.tsv','w') as out:
 for g in sorted(P['pair']):
  x='missing' if g in P['missing'] else call(W[g])
  if x=='downstream':x='linked' if g in P['hit'] else 'reverse'
  t=T[g]; b=re.match('[A-Za-z]*',g)[0]
  print(g,t,b,x,int(g in P['hit']),sep='\t',file=out)
  counts[x]+=1
  if len(t)>3:A[x].add((t,b))
print(counts)
for i in [1,2]:print(i,{k[:i] for k in A['linked']}&{k[:i] for k in A['separate']})
