from collections import Counter,defaultdict,namedtuple
from statistics import mean
from itertools import groupby
import gzip,csv,sys
print(sys.version)
B='F34PRr2__single_SemiBin_35_sub::F34PRr2_654391_2'
P='V13PRr1__single_SemiBin_60::V13PRr1_353643_46'
roles=['SBP_bac_11','BPD_transp_1','ABC_tran']
def role(s):
 return ''.join(k for k,x in zip('bpa',roles) if x in s.split(','))
tax={}
for g,c,t,l in list(csv.reader(open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t'))[1:]:
 tax[g]=(l.split(';')[3][3:],float(c)>=90 and float(t)<=5)
Gene=namedtuple('Gene','index strand id fam span ko role')
def test(arr,i,focal):
 if i+2>=len(arr):return 'missing downstream'
 n=4 if arr[i+2].role=='p' else 3
 core=arr[i:i+n]
 if len(core)!=n:return 'missing downstream'
 if len(set(r.strand for r in core))>1:return 'strand'
 if any(len(r.role)>1 for r in core):return 'multi'
 if ''.join(r.role for r in core) not in ('bpa','bppa'):return 'token'
 if any(not 540<=r.span<=1350 for r in core[1:-1]):return 'span'
 if any(r.fam in ['','-'] for r in core[1:-1]):return 'empty'
 if n==4 and core[1].fam==core[2].fam:return 'repeat'
 if any(r.fam in (B,P) for r in core[2 if focal else 0:]):return 'marker'
 if not i or len(arr)<=i+n:return 'outer'
 return core
a=[Gene(k,'-',k,k,600,'-',v) for k,v in enumerate('xbppax'[::-1])][::-1]
assert len(test(a,1,False))==4
assert test(a[:3]+[a[3]._replace(strand='+')]+a[4:],1,False)=='strand'
assert test(a[:3]+[a[3]._replace(fam=a[2].fam)]+a[4:],1,False)=='repeat'
print('synthetic tests pass')
D=defaultdict(lambda:defaultdict(list))
for l in gzip.open('../../P055/bins.gz','rt'):
 r=l.rstrip('\n').split('\t')
 D[r[0]][r[1]].append(Gene(int(r[2]),r[5],r[6],r[7],int(r[4])-int(r[3])+1,r[13],role(r[14])))
counts=Counter()
pairs={}
first=True
for g,ctg in D.items():
 records=[r for a in ctg.values() for r in a]
 if not tax[g][0] or not all(sum(r.fam==f for r in records)==1 for f in (B,P)):continue
 if not all(any(k in r.role and r.fam not in (B,P) for r in records) for k in 'bp'):continue
 counts['base']+=1
 candidates=[]
 for arr in ctg.values():
  arr.sort()
  if not any(r.fam==B or 'b' in r.role for r in arr):continue
  assert arr[-1].index-arr[0].index==len(arr)-1 and len({r.index for r in arr})==len(arr)
  for sign,seq in [('+',arr),('-',arr[::-1])]:
   for i,(r,s) in enumerate(zip(seq,seq[1:])):
    if sign!=r.strand or s.strand!=sign:continue
    focus=(r.fam,s.fam)==(B,P)
    if focus or ('b' in r.role and 'p' in s.role and {r.fam,s.fam}.isdisjoint((B,P))):
     candidates.append((focus,test(seq,i,focus)))
 if not any(k for k,v in candidates):continue
 counts['adjacent']+=1
 for k,v in candidates:counts[k,v if isinstance(v,str) else 'pass']+=1
 F=[v for k,v in candidates if k and isinstance(v,list)]
 C=[v for k,v in candidates if not k and isinstance(v,list)]
 if F and C:
  if first:print('pilot',F[0],C[0]);first=False
  pairs[g]=(F[0],C)
print(counts)
print('matched',len(pairs),len(set(tax[g][0] for g in pairs)))
with open('matched','w') as f:print(*sorted(pairs),file=f,sep='\n')
if len(pairs)<50 or len(set(tax[g][0] for g in pairs))<15:
 print('stop before scoring');quit()
for mode in ['primary','quality','length','KO']:
 d=defaultdict(list)
 for g,(x,others) in pairs.items():
  o,hq=tax[g]
  if mode=='quality' and not hq:continue
  if mode=='length':others=[y for y in others if all(4*a.span<=5*b.span<=6*a.span for a,b in zip(x[:2],y[:2]))]
  if mode=='KO':others=[y for y in others if x[1].ko==y[1].ko and x[1].ko not in ('','-')]
  if others:d[o].append((len(x)==4,mean(len(y)==4 for y in others)))
 xs,ys=zip(*[(mean(a),mean(b)) for a,b in (zip(*z) for z in d.values())]) if d else ([],[])
 if not xs:print(mode,0);continue
 delta=[a-b for a,b in zip(xs,ys)]
 print(mode,sum(map(len,d.values())),len(d),mean(xs),mean(ys),mean(delta),min(delta),max(delta))
 if len(delta)>1:print('leave one out',(sum(delta)-max(delta))/(len(delta)-1),(sum(delta)-min(delta))/(len(delta)-1))
print('raw matched', Counter(len(x) for x,y in pairs.values()),Counter(len(z) for x,y in pairs.values() for z in y))
print('first permease KO', Counter(x[1].ko for x,y in pairs.values()),Counter(z[1].ko for x,y in pairs.values() for z in y))
print('second permease family',Counter(x[2].fam for x,y in pairs.values() if len(x)==4))
