import csv,collections as c,sys
print(sys.version)
R,F,M=('F33PRr1__single_SemiBin_10::F33PRr1_1456961_16','F27Dr1__single_SemiBin_111::F27Dr1_263647_7','V30PRr1__self_SemiBin_1464::V30PRr1_1521815_49')
def slots(w):
 s=w[0]['strand']; t=1 if s=='+' else -1
 if -t in w and w[-t]['family']==R and w[-t]['strand']==s:return [w.get(-2*t,{}),w.get(t,{})]
for s,t in zip('+-',[1,-1]):
 w={0:dict(strand=s),-t:dict(strand=s,family=R),t:dict(family=M)}
 assert slots(w)==[{},w[t]]
 w[-t]['strand']='-' if s=='+' else '+'
 assert slots(w)==None
w=c.defaultdict(dict); copies=c.Counter()
for x in csv.DictReader(open('../P210/loci'),delimiter='\t'):
 g=x['genome']
 if x['offset']=='0':copies[g,x['family']]+=1
 if x['focal_family']==F:w[g,x['contig'],x['focal_index']][int(x['offset'])]=x
T={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
A,B=[c.defaultdict(set) for _ in range(2)]
G=set();n=0;plus=set();minus=set()
with open('slots.tsv','w') as f:
 for (g,i,j),a in w.items():
  if not slots(a):continue
  n+=1;G.add(g)
  for side,r in zip('UD',slots(a)):
   k=r.get('family','-');p=r.get('pfam','-')
   print(g,i,j,side,k,p,sep='\t',file=f)
   if k in [F,R]:continue
   A[k or '-'].add(g);B[','.join(sorted(p.split(','))) or '-'].add(g)
   if k==M:(plus if a[0]['strand']==r['strand'] else minus).add(g)
assert (n,len(G),len(plus),len(minus),len(A['-']))==(252,251,16,3,24)
S={g for g in G if copies[g,R]==copies[g,F]==1}
assert len(S)==230
O={o:{g for g in G if T[g]==o} for o in sorted({T[g] for g in G if len(T[g])>3})}
for name,X in [('family',A),('pfam',B)]:
 U=X.pop('-');X['unseen']=set()
 def bound(H):return max(len((x|U)&H) for x in X.values())
 print(name,len(X)-1,'missing',len(U),'max',max(map(len,X.values())),'bound',bound(G),'single',len(S),bound(S))
 print('orders',len(O),sum(map(len,O.values())),'weighted upper',max(sum(len(h&(x|U))/len(h) for h in O.values())/len(O) for x in X.values()),'worst omission',max(bound(G-h)/len(G-h) for h in O.values()))
 with open(name+'.tsv','w') as f:
  for k,x in sorted(X.items(),key=lambda z:(-len(z[1]),z[0])):
   print(k,len(x),len(x|U),sum(bool(h&x) for h in O.values()),sep='\t',file=f)
