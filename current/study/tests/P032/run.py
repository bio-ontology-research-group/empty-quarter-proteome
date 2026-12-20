import csv,gzip,sys,collections as c
from pathlib import Path
from math import comb
from fractions import Fraction
from statistics import mean
p=Path('../analysis/sorting_draft')
a='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
b='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
def score(rows):
 f=rows[0]['strand']
 assert f in '+-'
 i=1 if f=='+' else -1
 r=rows.get(i,{})
 return (int((r.get('strand'),r.get('eggnog_og'),r.get('pfam'))==(f,'COG2059','Chromate_transp')),
 int(any(x['family']==a for j,x in rows.items() if j!=i)),int(r.get('family')==a))
toy={0:dict(strand='-',family=b),-1:dict(strand='-',eggnog_og='COG2059',pfam='Chromate_transp',family='x'),1:dict(family=a)}
assert score(toy)==(1,1,0)
toy[-1].update(pfam='-',family=a)
del toy[1]
assert score(toy)==(0,0,1)
print(sys.version,'toy passed')
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[4] for r in csv.DictReader(open(p/'inputs/taxonomy_r232.tsv'),delimiter='\t')}
loci=c.defaultdict(dict)
with gzip.open(p/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 h=f.readline().strip().split('\t')
 for l in f:
  if l.startswith(b+'\t'):
   r=dict(zip(h,l.rstrip('\n').split('\t')))
   j=int(r['offset'])
   if abs(j)>4:continue
   k=(r['genome'],r['contig'],int(r['focal_index']))
   assert j not in loci[k] and int(r['index'])==k[2]+j
   loci[k][j]=r
copies=c.Counter(g for g,*_ in loci)
data=[]
for (g,ct,i),rows in sorted(loci.items()):
 assert rows[0]['family']==b
 data.append((g,ct,i,copies[g],len(rows),tax[g],*score(rows)))
with open('tests/P032/counts.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow('genome contig idx copies window taxon transporter duf excluded_position'.split());w.writerows(data)
assert len(data)==167 and len(copies)==159 and sum(x[-3] for x in data)==70 and len({x[0] for x in data if any(x[-2:])})==27
def report(rows):
 print(len(rows),c.Counter(x[-3:] for x in rows))
report(data)
for j,cond in [(3,lambda v:v==1),(4,lambda v:v==9),(5,lambda v:len(v)>3)]:
 data=[x for x in data if cond(x[j])]
 report(data)
dist={0:Fraction(1)}
effects=[];hits=cases=0
for t in sorted(set(x[5] for x in data)):
 z=[x for x in data if x[5]==t]
 n=len(z);k=sum(x[-3] for x in z);m=sum(x[-2] for x in z);s=sum(x[-3]*x[-2] for x in z)
 if not (0<k<n and 0<m<n):continue
 effects.append(s/k-(m-s)/(n-k));hits+=s;cases+=m
 print(t,s,k,m-s,n-k,effects[-1])
 new=c.defaultdict(Fraction)
 for i in range(max(0,m+k-n),min(k,m)+1):
  for j,q in dist.items():new[i+j]+=q*Fraction(comb(k,i)*comb(n-k,m-i),comb(n,m))
 dist=new
assert sum(dist.values())==1
print('families cases hits min_tail',len(effects),cases,hits,float(dist[max(dist)]))
if len(effects)>=3 and cases>=10 and dist[max(dist)]<=.05:
 loo=[mean(effects[:i]+effects[i+1:]) for i in range(len(effects))]
 print(mean(effects),min(loo),max(loo),float(sum(v for i,v in dist.items() if i>=hits)))
