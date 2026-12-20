import csv,collections
R='F33PRr1__single_SemiBin_10::F33PRr1_1456961_16'
F='F27Dr1__single_SemiBin_111::F27Dr1_263647_7'
M='V30PRr1__self_SemiBin_1464::V30PRr1_1521815_49'
def pair(w):
 s=w[0][1]
 t=1 if s=='+' else -1
 if w.get(t,())[:2]==(F,s):return [w.get(k,(None,None,None)) for k in (-t,2*t)]
for sign,m in [('+',1),('-',-1)]:
 w={0:(R,sign),m:(F,sign),2*m:(M,sign)}
 assert pair(w)[1][0]==M and not pair({-k:v for k,v in w.items()})
orders={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
windows=collections.defaultdict(dict)
copies=collections.Counter()
for r in csv.DictReader(open('../../P210/loci'),delimiter='\t'):
 g=r['genome']
 if r['offset']=='0':copies[g,r['family']]+=1
 if r['focal_family']!=R:continue
 i=int(r['focal_index'])
 windows[g,r['contig'],i][int(r['index'])-i]=(r['family'],r['strand'],r['pfam'])
carrier=set(); co=set();unknown=set();A=collections.defaultdict(set);B=collections.defaultdict(set);n=0;miss=set()
for (g,c,i),w in windows.items():
 p=pair(w)
 if not p:continue
 carrier.add(g);n+=1
 for f,s,dom in p:
  if f in (R,F):continue
  if not f or f=='-':unknown.add(g)
  else:A[f].add(g)
  if f==M and s==w[0][1]:co.add(g)
  if dom and dom!='-':B[tuple(sorted(set(dom.split(','))))].add(g)
  else:miss.add(g)
print(n,len(carrier),len(co),len(unknown),len(A))
assert (n,len(carrier),len(co),len(unknown))==(252,251,16,24)
def scores(A,u,g):
 return max(len(a&g) for a in A.values()), max(len((a|u)&g) for a in A.values()),len(g)
print(scores(A,unknown,carrier))
for f,a in sorted(A.items(),key=lambda z:-len(z[1]))[:5]:
 print(f,len(a),len(a|unknown),len({orders[g] for g in a}-{ 'o__'}))
print('single',scores(A,unknown,{g for g in carrier if copies[g,R]==copies[g,F]==1}))
O={o:{g for g in carrier if orders[g]==o} for o in {orders[g] for g in carrier} if len(o)>3}
print(len(O),sum(map(len,O.values())))
print('drop',max((b/d,b,d) for _,b,d in (scores(A,unknown,carrier-x) for x in O.values())))
print('equal',max(sum(len(a&x)/len(x) for x in O.values())/len(O) for a in A.values()),max(sum(len((a|unknown)&x)/len(x) for x in O.values())/len(O) for a in A.values()))
print('domains',len(miss),scores(B,miss,carrier))
dom=max(B,key=lambda k:len(B[k]))
print(dom,len(B[dom]),len(B[dom]|miss))
for f,a in sorted(A.items(),key=lambda z:-len(z[1]))[:5]:
 print(f,collections.Counter((j,s==w[0][1],d) for w in windows.values() for j,(k,s,d) in enumerate(pair(w) or ()) if f==k))
u={g for (g,c,i),w in windows.items() if pair(w) and pair(w)[0][1]==w[0][1] and pair(w)[0][2]==','.join(dom)}
print('upstream same strand',len(u),len({orders[g] for g in u}-{'o__'}),len({pair(w)[0][0] for w in windows.values() if pair(w) and pair(w)[0][1]==w[0][1] and pair(w)[0][2]==','.join(dom)}))
