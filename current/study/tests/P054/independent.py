import csv,itertools,gzip,math,statistics
from collections import defaultdict
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
def read(name):return csv.DictReader(open(name),delimiter='\t')
targets={r['gene_n']:r for r in read('../P053/targets')}
orders={r['g']:r['order'] for r in targets.values()}
good={r['genome'] for r in read('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv') if float(r['checkm_completeness'])>=90 and float(r['contamination'])<=5}
ct=defaultdict(list)
prev=defaultdict(set)
for row in csv.reader(gzip.open('../P052/bins.gz','rt'),delimiter='\t'):
 if row[0] in orders:
  ct[tuple(row[:2])].append(row)
  prev[row[7]].add(row[0])
focal={}
other=defaultdict(list)
flanks={}
yci={}
for (g,c),rows in ct.items():
 rows.sort(key=lambda r:int(r[3]))
 for i,r in enumerate(rows):
  k=r[6]
  if k not in targets:continue
  assert r[11]=='COG4941'
  d=1 if r[5]=='+' else -1
  y=rows[i-d]
  assert y[5]==r[5] and y[11]=='COG3795' and int(y[2])+d==int(r[2])
  yci[k]=y[7]
  if targets[k]['f']=='True':focal[g]=k
  else:other[g].append(k)
  if min(i-2*d,i+d)<0 or max(i-2*d,i+d)>=len(rows):continue
  left,right=rows[i-2*d],rows[i+d]
  assert int(left[2])+3*d==int(right[2])
  flanks[k]=left[7],right[7]
assert len(yci)==216 and len(set(yci[i] for i in focal.values()))==1
seq={r.id:str(r.seq).strip('*') for r in SeqIO.parse(gzip.open('../P053/members.gz','rt'),'fasta') if r.id in targets}
align=Align.PairwiseAligner()
align.substitution_matrix=substitution_matrices.load('BLOSUM62')
align.open_gap_score=-11
align.extend_gap_score=-1
norm={k:math.sqrt(align.score(s,s)) for k,s in seq.items()}
def sim(l,r):return align.score(seq[l],seq[r])/norm[l]/norm[r]
allpairs=present=shared=0
matches=[]
for g,h in itertools.combinations(sorted(orders),2):
 if orders[g]==orders[h]:continue
 allpairs+=1
 a,b=focal[g],focal[h]
 if a not in flanks or b not in flanks:continue
 present+=1
 score=sim(a,b)
 candidates=[(abs(score-sim(c,d)),c,d) for c,d in itertools.product(other[g],other[h]) if c in flanks and d in flanks and yci[c]==yci[d]]
 if not candidates:continue
 shared+=1
 delta,c,d=min(candidates)
 if delta<=.05:matches.append((g,h,a,b,c,d))
gens={k for m in matches for k in m[:2]}
def combo(m):return tuple(sorted(orders[x] for x in m[:2]))
num=(len(gens),len({orders[g] for g in gens}),len(set(map(combo,matches))))
print(allpairs,present,shared,len(matches),num)
assert all(a>=b for a,b in zip(num,(20,4,5)))
def compare(l,r):
 x,y=l
 u,v=r
 return int(x==u and y==v and all(t not in ('','-') for t in l)),int(x==u),int(y==v),int(x==v and y==u)
assert compare(('a','b'),('a','b'))==(1,1,1,0) and compare(('a','b'),('b','a'))==(0,0,0,1) and not compare(('a','-'),('a','-'))[0]
print([(x,flanks[x]) for x in matches[0][2:]])
def summarize(tag,subset):
 data=defaultdict(list)
 for m in subset:
  a,b,c,d=[flanks[x] for x in m[2:]]
  data[combo(m)].append(compare(a,b)+compare(c,d))
 agg=[list(map(statistics.mean,zip(*values))) for values in data.values()]
 avg=list(map(statistics.mean,zip(*agg)))
 print(tag,len(subset),len(data), list(map(sum,zip(*itertools.chain.from_iterable(data.values())))),avg,avg[0]-avg[4] if avg else None)
summarize('overall',matches)
for o in sorted(set(orders.values())):summarize(o,[m for m in matches if o not in combo(m)])
summarize('quality',[m for m in matches if set(m[:2])<=good])
summarize('rare',[m for m in matches if all(len(prev[t])<=17 for x in m[2:] for t in flanks[x])])
