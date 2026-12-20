import gzip,csv,subprocess,collections,statistics,math,sys
def direction(s):return {'+':1,'-':-1}[s]
def score(f,n):return int(n['strand']==f['strand'] and 'SPW' in n['pfam'].split(','))
def hits(name,path):
 subprocess.run(['hmmsearch','--cut_ga','--domtblout',name,'../P028/model',path],stdout=subprocess.DEVNULL,check=True)
 h=collections.Counter()
 for l in open(name):
  if l.startswith('#'):continue
  t=l.split();h[t[0]]=max(h[t[0]],int(t[16])-int(t[15])+1)
 return h
assert direction('-')==-1 and direction('+')==1
assert [score(dict(strand='-'),dict(strand=s,pfam=p)) for s,p in [('-','SPW,VKOR'),('+','SPW'),('-','SPWX')]]==[1,0,0]
assert hits('pilot','../P028/pilot.fa')=={'original':97}
print(sys.version,'pilot passed')
def rows(h):return csv.DictReader(h,delimiter='\t')
C={(r['g'],r['f']):r for r in rows(open('../P027/calls.tsv')) if r['primary']=='1'}
G=sorted({g for g,f in C if (g,'M14') in C and (g,'M30') in C})
assert set(G)=={r['genome'] for r in rows(open('../P027/span.tsv'))}
F=dict(zip(['M14','M30'],open('../P028/panel').read().split()))
W={}
for r in rows(gzip.open('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt')):
 if r['genome'] in G and r['focal_family'] in F.values():
  k=r['genome'],r['focal_family'],int(r['offset'])
  assert k not in W
  W[k]=r
M={}
for l in gzip.open('../P028/members.gz','rt'):
 if l.startswith('>'):
  if ' # ' in l:gene,a,b,s,attrs=l[1:].split(' # ')
 else:
  x=l.strip().rstrip('*')
  M[gene]=(int(a),int(b),int(s),x,int('partial=00' in attrs and not set(x)-set('ACDEFGHIKLMNPQRSTVWY')))
R={}
with open('query.fa','w') as out:
 for g in G:
  for f,id in F.items():
   c=C[g,f];z=W[g,id,0];d=direction(z['strand'])
   assert c['gene']==z['gene']
   n=W.get((g,id,d))
   if not n:print('missing',g,f);continue
   j=n['gene'];a,b,s,x,ok=M[j]
   assert (a,b,s)==(int(n['start']),int(n['end']),direction(n['strand']))
   assert j==z['gene'].rsplit('_',1)[0]+'_'+str(int(z['index'])+d) and n['contig']==z['contig']
   gap=a-int(z['end'])-1 if d==1 else int(z['start'])-b-1
   R[g,f]=dict(genome=g,order=c['order'],group=f,focal=z['gene'],next=j,same=int(d==s),gap=gap,length=len(x),complete=ok,pfam=n['pfam'],annotation=score(z,n))
   print('>'+j,x,'>rev'+j,x[::-1],sep='\n',file=out)
h=hits('domains','query.fa')
for r in R.values():
 j=r['next'];r.update(span=h[j],reverse=h['rev'+j],profile=int(r['same'] and h[j]>=70))
with open('rows.tsv','w') as out:
 w=csv.DictWriter(out,list(r),delimiter='\t');w.writeheader();w.writerows(R.values())
P=[(R[g,'M14'],R[g,'M30']) for g in G if all((g,f) in R for f in F)]
print('pairs',len(P),'distinct neighbours',len(set(r['next'] for r in R.values())),'shared with focal',set(r['next'] for r in R.values())&set(r['focal'] for r in R.values()))
for A in zip(*P):
 print(A[0]['group'],collections.Counter((r['annotation'],r['profile']) for r in A),'overlap',sum(r['gap']<0 for r in A),'complete',sum(r['complete'] for r in A),'reverse max',max(r['reverse'] for r in A),'median aa',statistics.median(r['length'] for r in A),'same',sum(r['same'] for r in A))
 print([(r['pfam'],r['gap'],r['span']) for r in A if r['annotation'] and r['pfam']!='SPW' or r['annotation']!=r['profile']])
def summary(p,k,test=False):
 D=collections.defaultdict(list)
 for a,b in p:
  assert a['order']==b['order'] and a['order']
  D[a['order']].append(a[k]-b[k])
 v=list(map(statistics.mean,D.values()))
 print(k,len(p),len(v),collections.Counter((a[k],b[k]) for a,b in p),D)
 if len(v)>1:
  u=[statistics.mean(v[:i]+v[i+1:]) for i in range(len(v))]
  print(statistics.mean(v),min(u),max(u))
 if test:
  n=sum(x!=0 for x in v);m=sum(x>0 for x in v)
  print('sign',n,m,min(1,2*sum(math.comb(n,i) for i in range(min(m,n-m)+1))/2**n))
summary(P,'annotation',True)
summary(P,'profile')
summary([t for t in P if all(r['complete'] and r['gap']>=0 for r in t)],'profile')
