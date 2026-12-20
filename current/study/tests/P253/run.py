import csv,sys,gzip,collections,statistics
from statistics import median
print(sys.version)
def gap(a,b):
 x,y=sorted((a,b),key=lambda r:int(r['start']))
 return int(y['start'])-int(x['end'])-1
def same(rs):return len({r['strand'] for r in rs})==1
a,b=dict(start=11,end=19,strand='-'),dict(start=2,end=10,strand='-')
assert gap(a,b)==0 and same([a,b])
b.update(end=14,strand='+')
assert gap(b,a)==-4 and not same([a,b])
def rows(f):return csv.DictReader(f,delimiter='\t')
p={r['short']:r for r in rows(open('../P115/rows.tsv')) if r['c']!='NA'}
assert len(p)==len({x.split('::')[0] for x in p})==65
w=collections.defaultdict(dict)
m=open('../P028/panel').readline().strip()
for r in rows(gzip.open('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt')):
 if r['focal_family']!=m:continue
 k=r['genome']+'::'+r['contig']+'_'+r['focal_index']
 if k in p:
  i=int(r['offset']);assert i not in w[k]
  w[k][i]=r
assert w.keys()==p.keys()
eligible={};miss=collections.Counter()
for k,x in sorted(w.items()):
 d=1 if x[0]['strand']=='+' else -1
 assert x[0]['gene']==k and x[d]['gene']==p[k]['gene'] and gap(x[0],x[d])==int(p[k]['gap'])
 if any(i*d not in x for i in range(-1,4)):miss['edge']+=1;continue
 assert all(int(x[i*d]['index'])==int(x[0]['index'])+i*d for i in range(-1,4))
 t=[x[i*d] for i in range(3)]
 if not same(t):miss['strand']+=1;continue
 L=[int(r['end'])-int(r['start'])+1 for r in t]
 if any(n%3 for n in L):miss['frame']+=1;continue
 assert p[k]['order'] not in ('','NA')
 eligible[k]=t,L
print(miss,len(eligible),len({p[k]['order'] for k in eligible}))
if len(eligible)<25 or len({p[k]['order'] for k in eligible})<12:quit()
k=next(iter(eligible))
for r in eligible[k][0]:print(*(r[i] for i in ('gene','start','end','strand')))
if len(sys.argv)==1:quit()
A=[]
with open('pairs.tsv','w') as f:
 print('order','vk','spw','third','before','after','diff','len1','len2','len3',sep='\t',file=f)
 for k,((a,b,c),L) in eligible.items():
  x,y=gap(a,b),gap(b,c)
  print(p[k]['order'],k,b['gene'],c['gene'],x,y,y-x,*L,sep='\t',file=f)
  A.append((p[k]['order'],x,y,L))
def calc(A):
 D=collections.defaultdict(list)
 for o,x,y,L in A:D[o].append(y-x)
 v=list(map(median,D.values()))
 u=[median(v[:i]+v[i+1:]) for i in range(len(v))] if len(v)>1 else [0]
 print(len(A),len(v),sum(x>0 for x in v),sorted(v),median(v),median(y-x for o,x,y,L in A),min(u),max(u))
 return len(v),median(v),sum(x>0 for x in v)*3>=2*len(v) and median(y-x for o,x,y,L in A)>0 and min(u)>0
n,b,ok=calc(A)
if b>=20 and ok:
 for s in [[r for r in A if min(r[1:3])>=0],[r for r in A if .5<=r[3][2]/r[3][1]<=2]]:
  if s:calc(s)
  else:print('empty')
