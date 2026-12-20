from collections import defaultdict,Counter
from statistics import median
import csv
root='../../../analysis/sorting_draft/inputs/'
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open(root+'taxonomy_r232.tsv'),delimiter='\t')}
bad=set(open(root+'excl_pass90.txt').read().split())
w={}
calls=Counter()
for line in open('coords'):
 g,c,i,a,b,s,m,k=line.split()
 w[g,c,int(i)]=(int(a),int(b),s,m,k.split(','))
 if m=='1' and 'ko:K06720' in k.split(','):calls[g]+=1
expected={}
for (g,c,i),(_,_,s,m,k) in w.items():
 if calls[g]!=1 or m!='1' or 'ko:K06720' not in k:continue
 step=1 if s=='+' else -1
 q=[w.get((g,c,i+j*step)) for j in [-2,-1,0,1]]
 if not all(q) or not all(a[2]==s and 'ko:K'+ko in a[4] for a,ko in zip(q,['06718','00836','06720','10674'])):continue
 if tax[g]=='o__':continue
 d=[y[0]-x[1]-1 if step==1 else x[0]-y[1]-1 for x,y in zip(q,q[1:])]
 expected[g]=[tax[g],*d,min(d[2]-d[0],d[2]-d[1]),g not in bad and all(len(a[4])==1 and (a[1]-a[0]+1)%3==0 for a in q)]
actual={g:[o,int(a),int(b),int(c),int(d),s=='True'] for g,o,a,b,c,d,s in list(csv.reader(open('bins.tsv'),delimiter='\t'))[1:]}
print(len(expected),len(actual),len(expected.keys()-actual.keys()),actual.keys()-expected.keys())
assert all(expected[g]==v for g,v in actual.items())
eligible={r['genome'] for r in csv.DictReader(open('../P041/counts.tsv'),delimiter='\t') if r['full']=='1'}
assert {g:v for g,v in expected.items() if g in eligible}==actual
for strict in [False,True]:
 groups=defaultdict(list)
 for o,a,b,c,d,s in actual.values():
  if s or not strict:groups[o].append(d)
 med=list(map(median,groups.values()))
 print(sum(map(len,groups.values())),sum(d>0 for v in groups.values() for d in v),len(med),sum(x>0 for x in med),median(med))
f=set(open(root+'gunc_pg3_not_pass.txt').read().split())
traits={r['mag'] for r in csv.DictReader(open(root+'genome_traits.tsv'),delimiter='\t') if float(r['completeness'])<90}
assert bad==f|traits
print('Exclusions reconstructed',len(bad))
for line in open('coords'):
 if line.startswith('V33PRr1__self_SemiBin_576 V33PRr1_847680 '):print(line.strip())
