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
A=[]
for g in G:
 B=[]
 for f,id in F.items():
  z=W[g,id,0];assert z['gene']==C[g,f]['gene']
  for side in (-1,1):
   d=direction(z['strand'])*side
   n=W.get((g,id,d))
   if not n:continue
   assert n['contig']==z['contig'] and int(n['index'])==int(z['index'])+d
   gap=int(n['start'])-int(z['end'])-1 if d>0 else int(z['start'])-int(n['end'])-1
   B.append(dict(g=g,order=C[g,f]['order'],f=f,side=side,gene=n['gene'],gap=gap,same=int(z['strand']==n['strand']),start=n['start'],end=n['end'],strand=n['strand'],pfam=n['pfam'],anno=score(z,n)))
 if len(B)==4:A.extend(B)
print(len(A)//4,len(set(r['order'] for r in A)))
assert len(A)>=80 and len(set(r['order'] for r in A))>=10
with open('windows.tsv','w') as o:
 w=csv.DictWriter(o,A[0],delimiter='\t');w.writeheader();w.writerows(A)
open('ids_all','w').writelines(j+'\n' for j in sorted(set(r['gene'] for r in A)))
