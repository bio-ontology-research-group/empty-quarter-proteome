import csv,gzip,collections,statistics,sys
m=statistics.median
def read(f):return csv.DictReader(open('../../'+f),delimiter='\t')
A={r['short']:r for r in read('P115/rows.tsv') if r['c'].isdigit()}
B={r['gene']:r for r in read('P027/calls.tsv') if r['primary']=='1' and r['f']=='M14' and r['c']=='2'}
assert len(A)==len(set(B[j]['g'] for j in A))==65
fam=open('../../P028/panel').readline().strip()
T={}
for r in gzip.open('../../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt'):
 if r.startswith(fam+'\t'):
  _,g,c,i,d,k,a,b,s,j=r.split('\t')[:10]
  assert int(k)==int(i)+int(d)
  T[j]=(s,int(a),int(b))
def eligible(x,y,z):
 return x[0]==y[0]==z[0] and all((v[2]-v[1]+1)%3==0 for v in (x,y,z))
def gap(x,y):return max(x[1],y[1])-min(x[2],y[2])-1
x,y,z=('-',15,20),('-',9,14),('-',5,10)
assert eligible(x,y,z) and gap(x,y)==0 and gap(y,z)==-2 and not eligible(x,y,('+',5,10))
keep=[];missing=collections.Counter()
for j,r in sorted(A.items()):
 p,n=j.rsplit('_',1)
 d=1 if T[j][0]=='+' else -1
 ids=[p+'_'+str(int(n)+v*d) for v in range(-1,4)]
 assert ids[2]==r['gene'] and r['order']==B[j]['order'] and r['order']
 if not all(i in T for i in ids):missing['edge']+=1
 elif not eligible(*(T[i] for i in ids[1:4])):missing['strand/frame']+=1
 else:keep.append((r['order'],ids[1:4]))
print(sys.version,missing,len(keep),len(set(o for o,i in keep)))
if len(keep)<25 or len(set(o for o,i in keep))<12:sys.exit('STOP')
print(keep[0],list(map(T.get,keep[0][1])))
data=[]
for o,ids in keep:
 a,b,c=map(T.get,ids)
 u,v=gap(a,b),gap(b,c)
 assert u==int(A[ids[0]]['gap'])
 data.append((o,ids[0],u,v,v-u,(c[2]-c[1]+1)/(b[2]-b[1]+1)))
with open('data.tsv','w') as f:csv.writer(f,delimiter='\t').writerows(data)
def summary(rows):
 D=collections.defaultdict(list)
 for r in rows:D[r[0]].append(r[4])
 V=list(map(m,D.values()))
 omit=[m(V[:i]+V[i+1:]) for i in range(len(V))]
 n=sum(x>0 for x in V)
 pooled=m(r[4] for r in rows)
 print(len(rows),len(V),n,m(V),pooled,min(omit),max(omit))
 return 3*n>=2*len(V) and m(V)>=20 and pooled>0 and min(omit)>0
if summary(data):
 summary([r for r in data if min(r[2:4])>=0])
 summary([r for r in data if .5<=r[-1]<=2])
