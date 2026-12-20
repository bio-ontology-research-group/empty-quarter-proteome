import csv,collections,itertools
def order(a):
 s=a[0][1]
 return {k*(1 if s=='+' else -1):x if t==s else x.lower() for k,(x,t) in a.items()}
for d,s in [(1,'+'),(-1,'-')]:
 assert order({0:('F',s),-d:('R',s),d:('M',s)})=={0:'F',-1:'R',1:'M'}
assert order({0:('F','+'),1:('M','-')})[1]=='m'
T={r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in csv.DictReader(open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
w=collections.defaultdict(dict)
names=dict(zip(sorted(set(r['focal_family'] for r in csv.DictReader(open('loci'),delimiter='\t'))),'FRM'))
for r in csv.DictReader(open('loci'),delimiter='\t'):
 k=r['genome'],r['contig'],int(r['focal_index']),names[r['focal_family']]
 i=int(r['offset'])
 assert i==int(r['index'])-k[2] and i not in w[k]
 w[k][i]=names.get(r['family'],'.'),r['strand']
C=collections.defaultdict(list)
with open('calls.tsv','w') as f:
 for k,a in w.items():
  g,c,j,x=k
  b=order(a)
  assert b[0]==x
  C[x].append(g)
  def add(label):
   C[label].append(g)
   print(label,g,c,j,x,a[0][1],''.join(b.get(i,'?') for i in range(-2,3)),sep='\t',file=f)
  if x=='F' and b.get(-1)=='R':
   add('pair')
   if -2 not in b or 1 not in b:add('missing')
   if 'M' in (b.get(-2),b.get(1)):add('hit')
   if 'm' in (b.get(-2),b.get(1)):add('reverse')
  triple=''.join(b.get(i,'?') for i in [-1,0,1])
  if set(triple)==set('MRF'):add(triple)
assert (len(C['pair']),len(set(C['pair'])))==(252,251)
for key in list('MRF')+['pair','missing','hit','reverse']+list(map(''.join,itertools.permutations('MRF'))):
 l=C[key]
 print(key,len(l),len(set(l)),*[len({T[g][i] for g in l if len(T[g][i])>3}) for i in [5,3,1]])
print('upper',len(set(C['missing']+C['hit'])))
