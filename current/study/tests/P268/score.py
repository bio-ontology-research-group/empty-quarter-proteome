from gate import *
import scipy
from scipy.stats import binomtest
print(scipy.__version__)
assert len(best)>=8
def classify(k,dom):
 dom=set(dom.split(','))
 if k=='ko:K02390' and 'FlaE' in dom:return 'H'
 if k=='ko:K02410' and {'FliG_C','FliG_M','FliG_N'}<=dom:return 'M'
 return {'ko:K01803':'T','ko:K00873':'P'}.get(k)
assert classify('ko:K02390','Flg_bb_rod,Flg_bbr_C') is None and classify('ko:K02390','FlaE,Flg_bb_rod')=='H'
labels={}
for line in gzip.open(p/'og_annot.tsv.gz','rt'):
 r=line.rstrip('\n').split('\t')
 tag=classify(r[4],r[5])
 if tag:labels[r[0]]=tag
assert not A&labels.keys()
F=defaultdict(set);selfs=set()
for line in gzip.open(base/'revision/order/raw/cluster.gz','rt'):
 k,v=line.split()
 if k in labels:
  if k==v:selfs.add(k)
  if v.split('::')[0] in U:F[k].add(v.split('::')[0])
listed=set()
for line in gzip.open(p/'og_by_species.tsv.gz','rt'):
 k,n,s=line.split()
 if k in labels:
  assert F[k]==set(s.split(','))&U
  listed.add(k)
print('families',Counter(labels.values()),'listed',Counter(labels[k] for k in listed))
assert selfs==labels.keys() and all(len(F[k])<5 for k in labels.keys()-listed)
Z={i:set.union(*(F[k] for k in labels if labels[k]==i)) for i in 'HMTP'}
with open(d/'pairs.tsv','w') as f:
 print('order','carrier','comparator','HMTP_carrier','HMTP_comparator',sep='\t',file=f)
 for o,(_,a,b) in sorted(best.items()):
  print(o,a,b,*(''.join(str(int(g in Z[i])) for i in 'HMTP') for g in [a,b]),sep='\t',file=f)
for i,j in ['HM','TP']:
 s=Z[i]&Z[j]
 c=Counter((a in s,b in s) for _,a,b in best.values())
 x,y=c[True,False],c[False,True];n=len(best)
 print(i+j,c,'net',(x-y)/n,'omit min',min((x-y-int(a)+int(b))/(n-1) for a,b in c))
 if x+y:print(binomtest(x,x+y,.5,'greater'),binomtest(x,x+y).proportion_ci())
