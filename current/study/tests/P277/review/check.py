import gzip,csv,sys
from collections import defaultdict
from statistics import mean
print(sys.version)
def score(s,i,j):
 step=1 if s[i]=='+' else -1
 d=(j-i)*step
 match=lambda k:all(s[i+k*t]==s[i] for t in range(1,abs(d)+1))
 return d,d>0 and match(step),match(-step) if 0<=i-step*abs(d)<len(s) else None
assert score('+++++',2,4)==score('-----',2,0)==(2,True,True)
assert score('+++-+',2,4)==(2,False,True)
assert score('+++++',2,0)==(-2,False,True)
assert score('---',2,0)==(2,True,None)
D='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
C='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
meta={x['genome']:x for x in csv.DictReader(open('tests/P276/linked.tsv'),delimiter='\t')}
win=defaultdict(list)
with gzip.open('../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 for x in csv.DictReader((l for l in f if l.startswith(('focal_family',C+'\t'))),delimiter='\t'):
  if abs(int(x['offset']))<=4:win[x['genome'],x['contig'],int(x['focal_index'])].append(x)
obs=defaultdict(list)
for (g,c,n),rows in win.items():
 if not any(x['family']==D for x in rows):continue
 rows.sort(key=lambda x:int(x['start']))
 s=''.join(x['strand'] for x in rows)
 assert set(s)<={'+','-'} and len(s)==len(rows)
 idx=[int(x['index']) for x in rows]
 assert idx==list(range(idx[0],idx[-1]+1))
 assert all(int(x['offset'])==int(x['index'])-n for x in rows)
 i=idx.index(n)
 assert rows[i]['family']==C
 for j,x in enumerate(rows):
  if x['family']==D:
   d,a,b=score(s,i,j)
   obs[g].append((a,b,len(rows)==9))
   print(g,c,n,s,d,a,b,len(rows)==9)
assert set(obs)==set(meta)
def report(gs):
 orders={meta[g]['order'] for g in gs}
 print('N orders',len(gs),len(orders))
 for k in range(2):
  if any(any(r[k]==None for r in obs[g]) for g in gs):continue
  vals={g:all(r[k] for r in obs[g]) for g in gs}
  print(k,sum(vals.values()),mean(vals.values()),mean(mean(vals[g] for g in gs if meta[g]['order']==o) for o in orders))
u=[g for g in obs if meta[g]['single']=='True']
assert all(len(obs[g])==1 for g in u)
m=[g for g in u if obs[g][0][1]!=None]
for title,gs in [('single',u),('matched',m),('all',obs),('full',[g for g in u if obs[g][0][2]])]:
 print(title)
 report(gs)
for o in sorted({meta[g]['order'] for g in u}):
 print('omit',o)
 report([g for g in u if meta[g]['order']!=o])
 report([g for g in m if meta[g]['order']!=o])
# Post hoc diagnostic only. Use genomic offsets directly.
other={}
for (g,c,n),rows in win.items():
 if g not in u or not any(x['family']==D for x in rows):continue
 by={int(x['offset']):x for x in rows}
 loc=next(k for k in by if by[k]['family']==D)
 assert loc!=0 and (loc>0)==(by[0]['strand']=='-')
 assert all(int(x['start'])<=int(x['end']) for x in rows)
 target=range(0,-loc+(1 if loc<0 else -1),1 if loc<0 else -1)
 if -loc in by:
  other[g]=all(by[k]['strand']==by[0]['strand'] for k in target)
print('Post hoc downstream',sum(other.values()),len(other))
