import gzip,csv,sys
from collections import defaultdict, Counter
from scipy.stats import binom
print(sys.version,binom.sf(14,20,.8))
def diff(a,b):
 def hit(v):return any('Na_H_antiport_1' in x.split(',') for x in v)
 return hit(a)!=hit(b)
assert diff(['x,Na_H_antiport_1','-'],['-','x']) and not diff(['Na_H_antiport_10','-'],['-','-'])
d='../analysis/sorting_draft/'
tax={x[0]:x[3].split(';')[5][3:] for x in list(csv.reader(open(d+'inputs/taxonomy_r232.tsv'),delimiter='\t'))[1:]}
a,b=open('tests/P036/ids').read().split()
r={x['id']:x['label'] for x in csv.DictReader(open('tests/P036/calls.tsv'),delimiter='\t') if x['rev']=='0'}
w=defaultdict(dict)
for l in gzip.open(d+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'):
 if not l.startswith((a+'\t',b+'\t')):continue
 t,g,c,i,o,j,*_=x=l.split('\t')
 if abs(int(o))>1:continue
 v=w[t,g,c,i]
 assert int(j)==int(i)+int(o) and int(o) not in v
 v[int(o)]=x[9],x[16]
 if o=='0':assert t==x[10] and r[x[9]]==('M32' if t==a else 'M33')
assert set(r)=={v[0][0] for v in w.values()}
z=defaultdict(lambda:defaultdict(list))
for (t,g,c,i),v in w.items():z[g][t].append(v)
joint=sorted(g for g in z if len(z[g])==2)
assert joint==sorted(x['genome'] for x in csv.DictReader(open('tests/P039/bins.tsv'),delimiter='\t'))
counts=Counter()
chosen={}
for g in joint:
 counts['joint']+=1
 if any(len(z[g][k])!=1 for k in (a,b)):continue
 counts['single']+=1
 p,q=[z[g][k][0] for k in (a,b)]
 if min(len(p),len(q))<3:continue
 counts['complete']+=1
 if len({s for v in (p,q) for s,_ in v.values()})!=6:continue
 counts['distinct']+=1
 if tax[g]:
  counts['named']+=1
  chosen.setdefault(tax[g],(g,p,q))
print(counts,len(chosen))
with open('tests/P091/blind.tsv','w') as f:
 for genus,(g,p,q) in chosen.items():
  print(g,genus,int(diff(*[[v[o][1] for o in (-1,1)] for v in (p,q)])),sep='\t',file=f)
print('informative',sum(int(l.split()[-1]) for l in open('tests/P091/blind.tsv')))
