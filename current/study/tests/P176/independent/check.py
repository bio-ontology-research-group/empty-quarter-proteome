import gzip,csv,sys
from itertools import combinations
from collections import Counter,defaultdict
from statistics import mean
print(sys.version)
cases=defaultdict(dict)
for r in csv.DictReader(open('../../P172/cases.csv')):
 assert r['focal'] not in cases[r['g']] or len(cases[r['g']])==1
 cases[r['g']][r['focal']]=r
cohort=[(x['1'],x['0']) for x in cases.values() if len(x)==2 and x['1']['two']=='1']
assert len(cohort)==80
contigs={x['b'].rsplit('_',1)[0] for pair in cohort for x in pair}
genes={}
for row in gzip.open('../../P055/bins.gz','rt'):
 r=row.rstrip('\n').split('\t')
 if r[6].rsplit('_',1)[0] in contigs: genes[r[6]]=r
def pair(r):
 tag,i=r['b'].rsplit('_',1)
 d=1 if genes[r['b']][5]=='+' else -1
 w=[genes[tag+'_'+str(int(i)+d*j)] for j in range(4+int(r['two']))]
 assert w[1][6]==r['p']
 a,f=w[-2:]
 assert 'ABC_tran' in a[14].split(',') and w[0][5]==a[5]
 return a[7],f[7],a[5]==f[5],int(a[4])-int(a[3])+1
print('pilot',cohort[0][0]['b'],pair(cohort[0][0]))
def agreement(a,b):
 return sum(a[k]*b[k] for k in a)/a.total()/b.total()
assert agreement(Counter('ab'),Counter('c'))==0 and agreement(Counter('ab'),Counter('a'))==.5
missing=Counter()
data=[]
for x,y in cohort:
 a,b=pair(x),pair(y)
 vals=a[:2]+b[:2]
 loss=[j for j,z in enumerate(vals) if z in ('','-','NA')]
 missing.update(loss)
 if not loss:data.append((x['g'],x['order'],vals,x['hq']=='True',a[2] and b[2],.8<=b[3]/a[3]<=1.2))
print('missing',missing,'shared',sum(r[2][0]==r[2][2] for r in data))
assert len(data)>=64 and len(set(r[1] for r in data))>=15
for j in range(4):print(Counter(r[2][j] for r in data).most_common(1))
for k in (0,3,4,5):
 D=defaultdict(list)
 for r in data:
  if r[k]:D[r[1]].append(r[2])
 print('subset',k,sum(map(len,D.values())),len(D))
 if len(D)<2:continue
 def calc(skip):
  a,f,b,g=[mean(agreement(Counter(z[j] for z in D[x]),Counter(z[j] for z in D[y])) for x,y in combinations(sorted(set(D)-{skip}),2)) for j in range(4)]
  return [a,f,b,g,a-f,b-g,a-f-b+g]
 print('marker A F, comparator A F, drops, excess',calc(None))
 if k==0:
  for col in zip(*(calc(x) for x in D)):print(min(col),max(col))
shortlist='../../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz'
targets={x['g']:x for x,y in cohort}
seen=Counter()
for line in gzip.open(shortlist,'rt'):
 r=line.rstrip('\n').split('\t')
 if r[1] not in targets:continue
 b=targets[r[1]]['b']
 if r[0]!=genes[b][7]:continue
 sign=1 if genes[b][5]=='+' else -1
 i=sign*int(r[4])
 if i not in (0,3,4):continue
 tag,num=b.rsplit('_',1)
 assert r[9]==tag+'_'+str(int(num)+i*sign) and r[10]==genes[r[9]][7]
 seen[i]+=1
print('shortlist verified by position',seen)
