import csv,gzip,sys,collections as C
print(sys.version)
def gap(a,b):
 c,i=a.rsplit('_',1);d,j=b.rsplit('_',1)
 return abs(int(i)-int(j)) if c==d else None
assert gap('m_c_1','m_c_3')==2 and gap('m_c_2','m_c_1')==1 and gap('m_c_1','m_c_4')>2 and gap('m_c_1','m_b_3')==None
root='../../../analysis/'
def read(f):return csv.DictReader(open(f),delimiter='\t')
panel={r['mag'] for r in read('../P105/model.tsv')}
t={}
for r in read(root+'sorting_draft/inputs/taxonomy_r232.tsv'):
 o,f=r['canonical_gtdb_r232_classification'].split(';')[3:5]
 if r['genome'] in panel and all(v[3:] not in ('','NA') for v in (o,f)):t[r['genome']]=(o,f)
def mag(g):return g.split('::')[0]
m=open('../P043/ids').read().strip()
calls={r['id']:int(r['complete']) for r in read('../P043/calls.tsv') if r['label']=='M108'}
cnt=C.Counter(map(mag,calls))
refs={mag(g):g for g,v in calls.items() if v and cnt[mag(g)]==1 and mag(g) in t}
l=C.defaultdict(dict)
with gzip.open(root+'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt') as z:
 for s in z:
  if s.startswith(m+'\t'):
   h=s.split('\t');a=h[1];i=int(h[4])
   if a in refs and abs(i)<=1:
    assert gap(h[9],refs[a])==abs(i)
    l[a][i]=h[10]
assert all(l[a][0]==m for a in refs)
pairs={a:(h[-1],h[1]) for a,h in l.items() if len(h)==3 and h[-1]!=h[1]}
print(len(cnt),len(refs),len(pairs),flush=True)
wanted={x for p in pairs.values() for x in p}|{m}
D=C.defaultdict(lambda:C.defaultdict(list))
for s in gzip.open(root+'revision/order/raw/cluster.gz','rt'):
 x,g=s.rstrip().split('\t')
 if x in wanted and (x==m or mag(g) in panel):D[x][mag(g)].append(g)
assert set(sum(D[m].values(),[]))==set(calls)
out=csv.writer(open('matches.tsv','w'),delimiter='\t')
out.writerow(['ref','order','family','carrier','relative','left','right','distance'])
for a,(x,y) in sorted(pairs.items()):
 assert min(gap(i,j) or 999 for i in D[x][a] for j in D[y][a])<=2
 for b in sorted(D[x].keys() & D[y].keys()):
  if b==a or t.get(b)!=t[a] or b in cnt and b not in refs:continue
  for i in D[x][b]:
   for j in D[y][b]:out.writerow([a,*t[a],int(b in cnt),b,i,j,gap(i,j)])
