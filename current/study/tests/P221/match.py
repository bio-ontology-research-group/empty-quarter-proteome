import gzip,csv,collections as c,sys
print(sys.version)
T={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
R='F33PRr1__single_SemiBin_10::F33PRr1_1456961_16'
P='MR_MLE_C,MR_MLE_N'
def length(x):return int(x[4])-int(x[3])+1
def key(x,d=0):return x[0],x[1],int(x[2])+d
if __name__=='__main__':
 I=set(); A=c.defaultdict(list);B=c.defaultdict(list)
 for l in gzip.open('bins.gz','rt'):
  x=l.rstrip('\n').split('\t')
  assert len(x)==16 and key(x) not in I
  I.add(key(x))
  if x[7]==R:A[x[0]].append(x)
  elif x[14]==P and x[7] not in ('','-'):B[x[0]].append(x)
 assert set(A)==set(open('ids').read().split())
 def valid(x):return x[14]==P and length(x)%3==0 and all(key(x,d) in I for d in (-1,1))
 C=c.Counter();O=set()
 with open('pairs','w') as f:
  for g,a in sorted(A.items()):
   if len(a)!=1 or len(T[g])<=3:continue
   C['single_named']+=1
   r=a[0]
   if not valid(r):continue
   C['valid']+=1
   b=[x for x in B[g] if valid(x)]
   if not b:continue
   C['both']+=1
   x=min(b,key=lambda x:(abs(length(r)-length(x)),x[6]))
   if abs(length(r)-length(x))*20>3*length(r):continue
   O.add(T[g]);C['matched']+=1
   print(g,T[g],r[6],x[6],length(r),length(x),sep='\t',file=f)
 print(len(I),C,len(O))
