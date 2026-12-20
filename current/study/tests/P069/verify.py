import gzip,csv
from pathlib import Path
r=Path('../analysis')
i=r/'sorting_draft/inputs'
def read(p):return csv.reader(open(p),delimiter='\t')
markers={v[0]:v[13] for v in read(r/'revision/biology/results/figure3d_source_rows.tsv') if v[12]=='N' and v[19]=='original' and v[1] in ('RS','RD') and v[2]=='+'}
tax={g:(t.split(';')[3],float(x)>=90 and float(y)<5) for g,x,y,t in list(read(i/'taxonomy_r232.tsv'))[1:]}
matrix={k:[] for k in markers}
for line in gzip.open(i/'og_by_species.tsv.gz','rt'):
 k,_,s=line.rstrip('\n').split('\t')
 if k in markers:matrix[k]=s.split(',')
a,b=sorted([k for k in markers if markers[k]=='ko:K02392'],key=lambda k:-len(matrix[k]))
def verify():
 assert len(matrix)==18 and [len(matrix[k]) for k in [a,b]]==[520,38]
 for h in (False,True):
  G=[[g for g in matrix[k] if not h or tax[g][1]] for k in [a,b]]
  O=[{tax[g][0] for g in l} for l in G]
  assert not O[0]&O[1] and [len(l) for l in G+O]==([238,26,33,4] if h else [520,38,41,4])
verify()
for k in matrix:
 if k not in [a,b]:print(markers[k],sum(g in matrix[b] for g in matrix[k]),len(matrix[k]))
original=matrix[b][0]
matrix[b][0]=matrix[a][0]
try: verify()
except AssertionError:print('planted overlap rejected')
else:raise ValueError
matrix[b][0]=original
excluded='V42PRr2__single_SemiBin_33'
assert excluded in tax and len(tax)==5438
for k in matrix:
 assert len(set(matrix[k]))==len(matrix[k])
 if excluded in matrix[k]:print('excluded carrier',markers[k],len(matrix[k]))
 matrix[k]=[g for g in matrix[k] if g!=excluded]
 if k not in (a,b):assert 2*len(set(matrix[k])&set(matrix[b]))>len(matrix[k])
print('soil',[(len(matrix[k]),len(set(tax[g][0] for g in matrix[k])),sum(tax[g][1] for g in matrix[k])) for k in (a,b)])
verify()
fractions=[len(set(matrix[k])&set(matrix[b]))/len(matrix[k]) for k in matrix if k not in (a,b)]
assert len(fractions)==16 and min(fractions)==35/59 and max(fractions)==1
print('soil per-marker fractions',fractions)
