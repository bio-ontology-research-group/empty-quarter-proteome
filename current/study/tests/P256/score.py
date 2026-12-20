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
M={}
for l in gzip.open('members.gz','rt'):
 if l.startswith('>'):
  if ' # ' in l:gene,a,b,s,attrs=l[1:].split(' # ')
 else:
  x=l.strip().rstrip('*')
  M[gene]=(int(a),int(b),int(s),x,int('partial=00' in attrs and not set(x)-set('ACDEFGHIKLMNPQRSTVWY')))
R={}
A=list(rows(open('windows.tsv')))
with open('query.fa','w') as o:
 for j in sorted(set(r['gene'] for r in A)):
  x=M[j][3]; print('>'+j,x,'>rev'+j,x[::-1],sep='\n',file=o)
h=hits('domains','query.fa')
D={r['genome'] for r in rows(open('../P028/mapping.tsv')) if r['intact']=='CN'}
P={(r['genome'],r['group']):r for r in rows(open('../P114/rows.tsv'))}
for r in A:
 j=r['gene'];a,b,s,x,ok=M[j]
 assert (a,b,s)==(int(r['start']),int(r['end']),direction(r['strand']))
 assert not h['rev'+j]
 same=int(r['same'])
 r.update(span=h[j],complete=ok,profile=int(same and h[j]>=70),anyhit=int(same and h[j]>0),upper=int(same and (h[j]>=70 or not ok or r['pfam']=='-')),clean=int(ok and int(r['gap'])>=0))
 k=r['g'],r['f']
 if r['side']=='1':assert int(P[k]['span'])==h[j] and P[k]['next']==j
 R[k+(int(r['side']),)]=r
with open('scores.tsv','w') as o:
 w=csv.DictWriter(o,A[0],delimiter='\t');w.writeheader();w.writerows(A)
G=sorted(set(r['g'] for r in A))
F=['M14','M30']
for label,S in [('all',G),('dual',sorted(D)),('clean',[g for g in G if all(R[g,f,i]['clean'] for f in F for i in [-1,1])])]:
 print(label,len(S),len({R[g,'M14',1]['order'] for g in S}))
 for key in ['profile','anno','anyhit','upper','same']:
  def pair(g,f):return tuple(int(R[g,f,i][key]) for i in [-1,1])
  print(key,*[dict(collections.Counter(pair(g,f) for g in S)) for f in F])
  if key=='profile':
   O=collections.defaultdict(list)
   for g in S:O[R[g,'M14',1]['order']].append(int(all(pair(g,F[0])))-int(all(pair(g,F[1]))))
   v=list(map(statistics.mean,O.values()));u=[statistics.mean(v[:i]+v[i+1:]) for i in range(len(v))]
   print(statistics.mean(v),min(u),max(u),sum(t>0 for t in v))
both=[g for g in G if R[g,'M14',-1]['profile']]
assert len(both)==1 and R[both[0],'M14',-1]['gene']==P[both[0],'M30']['focal'] and both[0] in D
alt=[g for g in G if int(R[g,'M14',-1]['anno'])]
assert len(alt)==1 and alt!=both and 'VKOR' in R[alt[0],'M14',-1]['pfam'].split(',')
with open('numbers.tex','w') as o:
 for k,S in [('spwafter',G),('spwdualafter',D)]:
  print(r'\expandafter\def\csname Result@'+k+r'\endcsname{'+str(sum(R[g,'M14',1]['profile'] for g in S))+'}',file=o)
assert len(D)==9
