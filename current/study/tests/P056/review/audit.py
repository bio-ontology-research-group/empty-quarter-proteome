import gzip,csv,re
from collections import defaultdict, Counter
from pathlib import Path
r=Path('../analysis')
p=r/'sorting_draft/inputs'
def read(f):return csv.reader(open(f),delimiter='\t')
focal={k:name for k,name,*_ in read(r/'submission/files/SupplementaryData3.tsv') if name in ('M67','M70')}
annot={}
for line in gzip.open(p/'og_annot.tsv.gz','rt'):
 if 'duf421' in line.lower():
  f=line.rstrip('\n').split('\t')
  if any(re.search(r'\bduf421\b',x,re.I) for x in f[5:]):annot[f[0]]=tuple(f[5:])
print(len(annot),Counter(annot.values()))
assert set(focal)<=annot.keys()
carriers=defaultdict(set)
size={}
for line in gzip.open(p/'og_by_species.tsv.gz','rt'):
 k=line.split('\t',1)[0]
 if k in annot:
  ids=line.strip().split('\t')[-1].split(',')
  assert len(ids)==len(set(ids)) and k not in size
  size[k]=len(ids)
  for s in ids:carriers[s].add(focal.get(k,k))
print("missing",len(annot.keys()-size.keys()),sorted(annot.keys()-size.keys())[:5])
print(len(carriers),sum(size.values()),Counter(map(len,carriers.values())))
for k,n in focal.items():print(n,k,size[k])
with open('tests/P056/review/groups.tsv','w') as f:
 for k in sorted(annot): print(k,size.get(k),*annot[k],sep='\t',file=f)
members=defaultdict(set)
for k,v in read('tests/P056/review/joined.tsv'):members[k].add(v.split('::')[0])
assert members.keys()==annot.keys()
for k,v in members.items():
 label=focal.get(k,k)
 if k in size:assert v=={i for i in carriers if label in carriers[i]}
 for i in v:carriers[i].add(label)
print('all groups',len(members),len(carriers),sum(map(len,members.values())))
tax={k:v.split(';')[4:6] for k,_,_,v in read(p/'taxonomy_r232.tsv') if k!='genome'}
skip=set(open(p/'excl_pass90.txt').read().split())
q=read(p/'q4_species_pref.tsv')
site=next(q).index('km_all_nsite')
eligible={row[0] for row in q if int(row[site])>=10 and __import__("math").isfinite(float(row[site-1]))}-skip
assert carriers.keys()<=tax.keys()
eligible={i for i in eligible if tax[i][0]!="f__" and tax[i][1]!="g__"}
for subset in [set(carriers),eligible&carriers.keys()]:
 print('subset',len(subset))
 grouped=defaultdict(set)
 for s in subset:
  g=carriers[s]
  labels=frozenset(g&set(focal.values()))
  grouped[tuple(sorted(labels))+(len(g)-len(labels),)].add(s)
 print(sorted((str(k),len(v)) for k,v in grouped.items()))
 def genera(ids):return {(a,b) for i in ids for a,b in [tax[i]] if a!='f__' and b!='g__'}
 for m in ['M67','M70','either']:
  for kind in ['exclusive','shared','exclusive1','all']:
   def applicable(gs):
    a=gs&set(focal.values())
    if not a:return False
    if m!='either' and a!={m}:return False
    if kind=='all':return True
    if kind=='shared':return len(gs)>len(a)
    return len(gs)==len(a)==1
   controls={i for i in subset if not carriers[i]&set(focal.values()) and (kind!='exclusive1' or len(carriers[i])==1)}
   cases={i for i in subset if applicable(carriers[i])}
   pairs=genera(cases)&genera(controls)
   print(m,kind,len(cases),len(controls),len(pairs),len(set(x[0] for x in pairs)))
 for m in ['M67','M70']:
  addition=set()
  for i in subset:
   gs=carriers[i]
   if len(gs)!=2 or gs&set(focal.values())!={m}:continue
   if any(carriers[j]==gs-{m} and tax[i]==tax[j] for j in subset):addition.update(genera([i]))
  print(m,'addition',len(addition),len(set(x[0] for x in addition)))
for k,m in focal.items():
 x=[row for row in csv.reader(gzip.open(p.parent/'results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t') if row[0]==k and row[4]=='0']
 assert Counter(row[9] for row in x)==Counter(gene for group,gene in read('tests/P056/review/joined.tsv') if group==k)
 print(m,len(x),Counter(row[16] for row in x))
