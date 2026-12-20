import csv,gzip
from pathlib import Path
from collections import Counter
r=Path('../analysis')
s=r/'sorting_draft'
p=Path('tests/P056')
def rows(f):return csv.reader(open(f),delimiter='\t')
def mixed(x):return set(x.split(','))=={'DUF421','DUF1657'}
def tail(l,end):return l-end
assert not mixed('DUF4212,DUF1657') and tail(180,170)==tail(175,165)==10
focal={k:m for k,m,*_ in rows(r/'submission/files/SupplementaryData3.tsv') if m in ['M67','M70']}
tax={a:d.split(';')[3] for a,b,c,d in rows(s/'inputs/taxonomy_r232.tsv') if a!='genome'}
good=set(open(p/'dual').read().split())
subset={g for k,g in rows(p/'members') if k in focal}; good &= subset
hits={}
for line in open(p/'hmmsearch.tbl'):
 if line.startswith('#'):continue
 a=line.split()
 if a[0] in good and a[4]=='PF04239.19' and 2*(int(a[16])-int(a[15])+1)>=int(a[5]):
  assert a[0] not in hits
  hits[a[0]]=int(a[2]),int(a[18]),int(a[16])
assert hits.keys()==good
data=[]
for a in csv.reader(gzip.open(s/'results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t'):
 if a[0] not in focal or a[4]!='0':continue
 k,b,g,label=a[0],a[1],a[9],a[16]
 assert b==g.split('::')[0] and k==a[10]
 l,end,h=hits.get(g,(0,0,0))
 data.append((k,g,b,tax[b],label,l,tail(l,end),h))
assert Counter(x[:2] for x in data)==Counter((k,g) for k,g in rows(p/'members') if k in focal)
with open('tests/P057/data.tsv','w') as w:
 for x in data:print(*x,sep='\t',file=w)
for k,m in focal.items():
 x=[a for a in data if a[0]==k]
 print(m,Counter((a[4],bool(a[5])) for a in x))
 y=[a for a in x if mixed(a[4]) and a[5]]
 z=[a for a in x if a[4]=='DUF421' and a[5] and a[2] not in {i[2] for i in y}]
 print(len(set(i[2] for i in y)),Counter(i[3] for i in y))
 for o in ['all']+sorted(set(i[3] for i in y)):
  for group in [y,z]:
   t=[a for a in group if o=='all' or a[3]==o]
   print(o,len(t),[(min(v),max(v)) for v in list(zip(*t))[5:]])
