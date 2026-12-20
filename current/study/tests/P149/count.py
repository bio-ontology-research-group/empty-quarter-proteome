import csv,gzip,platform
from collections import Counter
from pathlib import Path
p=Path('../analysis')
d=p/'sorting_draft/inputs'
def group(rows):
 return {i for i,h in rows if h=='root-adjacent'}
def orders(t):
 return Counter(o for o in t if o.startswith('o__') and len(o)>3)
assert group([('x','root-adjacent')]*2+[('y','away from roots')])=={'x'}
assert orders(['o__A','o__',''])=={'o__A':1}
print(platform.python_version(),'pilot passed')
a=list(csv.DictReader(gzip.open(p/'revision/biology/results/all_marker_calls.tsv.gz','rt'),delimiter='\t'))
u,v=[group((x['family'],x['habitat']) for x in a if x['analysis']==s and 'TonB_dep_Rec' in x['pfam']+' '+x['desc']) for s in ('original','same_batch')]
assert len(u)==6 and len(v)==2 and v<=u
T={x['genome']:x['canonical_gtdb_r232_classification'].split(';') for x in csv.DictReader(open(d/'taxonomy_r232.tsv'),delimiter='\t')}
G={}
for l in gzip.open(d/'og_by_species.tsv.gz','rt'):
 i,_,s=l.rstrip().split('\t')
 if i in v:
  assert i not in G
  G[i]=set(s.split(','))
with open('tests/P149/carriers.tsv','w') as f:
 for i in sorted(v):
  assert {int(x['catalogue_species']) for x in a if x['family']==i}=={len(G[i])}
  print(i,len(G[i]), orders(T[g][3] for g in G[i]))
  for g in sorted(G[i]):print(i,g,*T[g][1:6],sep='\t',file=f)
print('overlap',len(set.intersection(*G.values())))
# Post hoc audit of the opposite direction in S6
neg={x['family'] for x in a if x['analysis']=='same_batch' and x['habitat']=='away from roots' and 'TonB_dep_Rec' in x['pfam']}
assert len(neg)==1
for l in gzip.open(d/'og_by_species.tsv.gz','rt'):
 i,_,s=l.rstrip().split('\t')
 if i in neg:
  h=set(s.split(','))
  print(i,len(h),orders(T[g][3] for g in h),Counter(T[g][1] for g in h))
  print('overlap with positive markers',len(h&set.union(*G.values())))
  assert len(h)==48 and h=={g for j,g in map(str.split,open('tests/P149/raw')) if j==i}
pos=next(G[i] for i in G if i.startswith('15PR'))
shared={T[g][3] for g in pos}&{T[g][3] for g in h}
print(len(pos|h),len(shared),sorted(shared))
assert len(pos|h)==79 and len(shared)==5
