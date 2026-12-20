from pathlib import Path
import csv,gzip,sys
from collections import Counter,defaultdict
S=Path('../../../../analysis/sorting_draft')
M='V54PRr1__self_SemiBin_137_sub::V54PRr1_714673_2'
def name(s):return s.lower() in {'ectoine dioxygenase','ectoine hydroxylase'}
def ko(s,k):return 'ko:'+k in s.split(',')
def near(x,y):return 0<abs(x-y)<=5
assert near(1,6) and not near(1,7) and not ko('ko:K106740','K10674')
expect={}
phy={}
with gzip.open(S/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 for x in csv.DictReader(f,delimiter='\t',quoting=csv.QUOTE_NONE):
  if x['focal_family']!=M: continue
  expect[x['genome'],x['contig'],int(x['focal_index']),int(x['offset'])]=(x['gene'],x['ko'])
  if abs(int(x['offset']))==1 and 'PhyH' in x['pfam'].split(','):phy[x['gene']]=name(x['product'])
print('P040',Counter(phy.values()),flush=True)
orders={x['genome']:x['canonical_gtdb_r232_classification'].split(';')[3] for x in csv.DictReader(open(S/'inputs/taxonomy_r232.tsv'),delimiter='\t')}
excluded=set(open(S/'inputs/excl_pass90.txt').read().split())
chunks=defaultdict(list)
cs=Counter(); ds=Counter(); ps=Counter(); complete=defaultdict(lambda:True)
dh=set(); ph=set(); local=set();plocal=set(); strands=Counter(); paired=Counter()
for ln in gzip.open('../bins.gz','rt'):
 g,t,i,l,r,b,id,m,_,_,product,_,_,k,*_=ln.rstrip('\n').split('\t')
 c=m==M and ko(k,'K06720')
 d=ko(k,'K10674')
 p=name(product)
 if c:cs[g]+=1
 if d:ds[g]+=1;dh.add(id)
 if p:ps[g]+=1;ph.add(id)
 chunks[g,t].append((int(i),int(l),b,id,m,k,c,d,p))
for (g,t),calls in chunks.items():
 calls.sort()
 for j,(i,l,b,id,m,k,c,d,p) in enumerate(calls):
  if m!=M:continue
  if c and min(j,len(calls)-1-j)<5:complete[g]=False
  for a in range(max(j-5,0),min(j+6,len(calls))):
   y=calls[a]
   assert expect.pop((g,t,i,a-j))==(y[3],y[5])
   if not c or not near(j,a):continue
   if y[7]:
    local.add(g)
    strands[b+y[2]]+=1
    paired[g]+=1
   if y[8]:plocal.add(g)
assert not expect
print('C genes,genomes,copy distribution',sum(cs.values()),len(cs),Counter(cs.values()))
print('D, product, D alone, product alone',len(dh),len(ph),len(dh-ph),len(ph-dh))
print('D copies in C genomes',Counter(ds[g] for g in cs),'pairs',strands,Counter(paired.values()))
def report(group,h):
 n=len(group);u=len(group-h);l=sum(complete[g] for g in group-h)
 return (n,n-u,l,u,round(100*l/n,2),round(100*u/n,2))
group=set(cs)&set(ds)
print('co,local,lower,upper,%lower,%upper')
print('all',report(group,local),'pass',report(group-excluded,local),'products',report(set(cs)&set(ps),plocal))
for o in sorted({orders[g] for g in group}):
 a={g for g in group if orders[g]==o}
 print(o,report(a,local),report(group-a,local))
