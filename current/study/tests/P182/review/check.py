from collections import Counter,defaultdict
import csv, subprocess
from Bio import AlignIO,SeqIO

def align(f):
 with open(f+'.sto','w') as stream: subprocess.run(['hmmalign','../model.hmm',f],stdout=stream,check=True)
 a=AlignIO.read(f+'.sto','stockholm')
 cols=[j for j,x in enumerate(a.column_annotations['reference_annotation']) if x=='x']
 assert len(cols)==116
 return {r.id:(str(r.seq),cols) for r in a}
p=align('refs.fa')
e,cols=p['2HY5_1']
target=cols.index([i for i,x in enumerate(e) if x.isalpha()][77])
print('reference',target+1,[(i,s[c[target]]) for i,(s,c) in p.items()])
def targetpos(d):
 s,c=d
 a=c[target]
 if s[a]=='-':return None
 return sum(x.isalpha() for x in s[:a])
def table(f): return csv.DictReader(open(f),delimiter='\t')
t={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in table('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
l={r['gene']:r for r in table('../../P059/loci')}
focal={r['gene'] for r in table('../../P059/loci') if r['offset']=='0'}
hits=defaultdict(list)
for row in open('../pool.dom'):
 if row.startswith('#'):continue
 y=row.split()
 hits[y[0]].append((int(y[16])-int(y[15])+1>=.80*int(y[5]) and int(y[18])-int(y[17])+1>=.65*int(y[2])))
q={r.id:str(r.seq) for r in SeqIO.parse('../pool.fa','fasta') if hits.get(r.id)==[True] and r.id not in focal}
print('hits, passing',len(hits),len(q))
def positions(data,name):
 with open(name,'w') as out:
  for i,s in data.items():print('>'+i,s,sep='\n',file=out)
 return {i:targetpos(d) for i,d in align(name).items()}
a=positions(q,'hits.fa')
b=positions({i:q[i][:j]+'X'+q[i][j+1:] for i,j in a.items() if j!=None},'masked.fa')
keep={i:q[i][j] for i,j in b.items() if a[i]==j}
print('alignable, stable',len(b),len(keep))
g=lambda i:i.split('::')[0]
for near in (True,False):
 k=[i for i in keep if (i in l)==near]
 print(near,len(k), Counter(keep[i] for i in k),len(set(map(g,k))),Counter(t[g(i)] for i in k) if near else len({t[g(i)] for i in k}))
 if near:print(Counter(l[i]['pfam'] for i in k))
def frac(i):return (q[i].count('C')-(keep[i]=='C'))/(len(q[i])-1)
pairs=[]
for i in sorted(set(keep)&l.keys()):
 pool=[j for j in keep if j not in l and g(i)==g(j) and abs(len(q[i])-len(q[j]))<=len(q[i])*.2 and abs(frac(i)-frac(j))<=.02]
 if pool:
  j=min(pool,key=lambda j:(abs(len(q[i])-len(q[j])),j))
  pairs.append((i,j,t[g(i)],int(keep[i]=='C')-int(keep[j]=='C')))
print('pairs/genomes/orders',len(pairs),len({g(i) for i,*_ in pairs}),Counter(x[2] for x in pairs))
for x in pairs:print(*x)
from scipy.stats import binomtest
from statistics import mean
if len({x[2] for x in pairs})>=6:
 diffs=defaultdict(list)
 for i,j,o,d in pairs:diffs[g(i)].append(d)
 orders=defaultdict(list)
 for genome,ds in diffs.items():orders[t[genome]].append(mean(ds))
 scores=[mean(ds) for ds in orders.values()]
 print('order average',mean(scores),Counter(scores))
 if any(scores):
  test=binomtest(sum(x>0 for x in scores),sum(x!=0 for x in scores),alternative='greater')
  print(test,test.proportion_ci())
with open('stable.tsv','w') as stream:
 for i in sorted(keep):print(i,t[g(i)],int(i in l),a[i]+1,keep[i],sep='\t',file=stream)
