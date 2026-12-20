import gzip,csv,collections as c
from types import SimpleNamespace
base='../analysis/sorting_draft/'
def rows(file):
 for d in csv.DictReader(file,delimiter='\t'): yield SimpleNamespace(**d)
tax={r.genome:r for r in rows(open(base+'inputs/taxonomy_r232.tsv'))}
def orient(d):
 s=1 if d[0].strand=='+' else -1
 return {i*s:r for i,r in d.items()}
def score(d):
 def match(i,p):return i in d and d[i].strand==d[0].strand and d[i].pfam==p
 if -1 not in d or 1 not in d:return 'missing1'
 if not match(-1,'PepSY_TM_like_2'):return 'other upstream'
 if match(1,'ApbE'):return 'direct'
 if 2 not in d:return 'missing2'
 if not match(2,'ApbE'):return 'other downstream'
 if match(1,'DUF4198'):return 'quartet'
 return 'intervening'
for sign in [1,-1]:
 strand='+' if sign==1 else '-'
 d={sign*i:SimpleNamespace(strand=strand,pfam=p) for i,p in enumerate(['PepSY_TM_like_2','DUF2271','DUF4198','ApbE'],-1)}
 assert score(orient(d))=='quartet'
 d[sign].pfam='-'
 assert score(orient(d))=='intervening'
 d[sign].pfam='DUF4198'
 d[sign].strand='-' if sign==1 else '+'
 assert score(orient(d))=='intervening'
raw=c.defaultdict(dict)
for r in rows(gzip.open(base+'results/loci_three_families_genes.tsv.gz','rt')):
 if r.focal_family!='45PRr2__self_SemiBin_469_sub::45PRr2_43963_6': continue
 k=r.genome,r.contig,r.focal_index
 assert int(r.offset) not in raw[k] and int(r.index)-int(r.focal_index)==int(r.offset)
 raw[k][int(r.offset)]=r
D=list(map(orient,raw.values()))
copies=c.Counter(d[0].genome for d in D)
print(len(copies),c.Counter(copies.values()),c.Counter(d[0].pfam for d in D))
print(c.Counter(map(score,D)))
families=c.defaultdict(set)
for d in D:
 if score(d)=='quartet': families[d[1].family].add(d[0].genome)
print(c.Counter((d[1].pfam,d[1].strand==d[0].strand,bool(families[d[1].family]-{d[0].genome})) for d in D if score(d)=='intervening'))
counts=c.Counter()
genera=c.defaultdict(set)
for d in D:
 a=score(d)
 if a not in ['direct','quartet','intervening']:continue
 g=d[0].genome
 t=tax[g]
 genus=t.canonical_gtdb_r232_classification.split(';')[3:6]
 hq=float(t.checkm_completeness)>=90 and float(t.contamination)<=5
 internal=-2 in d and (2 if a=='direct' else 3) in d
 counts[a,internal,copies[g]==1,hq]+=1
 if a=='direct':
  x,y=sorted([d[0],d[1]],key=lambda r:int(r.start))
  gap=int(y.start)-int(x.end)-1
  print(g,genus,internal,hq,copies[g],gap,[int(d[i].end)-int(d[i].start)+1 for i in [-1,0,1]])
  if gap>=90:continue
 if internal and copies[g]==1 and genus[-1]!='g__':
  genera[a].add(tuple(genus))
  if hq:genera[a+'hq'].add(tuple(genus))
print(counts)
for q in ['','hq']:print(genera['direct'+q]&genera['quartet'+q])
for a in ('direct','quartet'):
 print(a,c.Counter(d[0].pfam for d in D if score(d)==a))
for d in D:
 if score(d)=='direct':
  print(tax[d[0].genome])
  for i,r in sorted(d.items()):print(i,r.pfam,r.product,r.family)
for d in D:
 if score(d)=='direct': print('upstream DUF4198',d[-3].strand,d[0].strand,len(families[d[-3].family]))
