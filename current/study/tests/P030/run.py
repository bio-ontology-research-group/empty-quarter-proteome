import csv,gzip,sys,collections as c
from pathlib import Path
p=Path('../analysis/sorting_draft')
out=Path('tests/P030')
a='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
b='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
def flags(rows):
 return (any(r['family']==b for r in rows),any('Chrome_Resist' in r['pfam'].split(',') for r in rows))
assert flags([dict(family=b,pfam='-')])==(True,False)
assert flags([dict(family='other',pfam='Chrome_Resist')])==(False,True)
print(sys.version,'toy passed')
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[4] for r in csv.DictReader(open(p/'inputs/taxonomy_r232.tsv'),delimiter='\t')}
car={}
for l in gzip.open(p/'inputs/og_by_species.tsv.gz','rt'):
 if l.startswith((a+'\t',b+'\t')):
  car[l.split()[0]]=set(l.strip().split('\t')[2].split(','))
print('carriers',len(car[a]),len(car[b]),len(car[a]&car[b]))
loci=c.defaultdict(list)
with gzip.open(p/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 h=f.readline().strip().split('\t')
 for l in f:
  if l.startswith((a+'\t',b+'\t')):
   r=dict(zip(h,l.rstrip('\n').split('\t')))
   if abs(int(r["offset"]))>4:continue
   loci[r['focal_family'],r['genome'],r['contig'],int(r['focal_index'])].append(r)
for k in (a,b):
 gs=[g for t,g,*_ in loci if t==k]
 print(k,len(gs),len(set(gs)),len(set(gs)^car[k]))
res=[]
for (t,g,ct,i),rows in loci.items():
 if t!=a:continue
 offsets={int(r['offset']) for r in rows}
 if len(offsets)!=len(rows) or 0 not in offsets or max(map(abs,offsets))>4:print(g,ct,i,[(r["offset"],r["index"]) for r in rows])
 assert len(offsets)==len(rows) and 0 in offsets and all(abs(x)<=4 for x in offsets)
 assert next(r for r in rows if r['offset']=='0')['family']==a
 for r in rows:
  if r['family']==b or 'Chrome_Resist' in r['pfam']:
   print(g,i,r['offset'],r['family'],r['pfam'])
  if r['family']==b:
   assert any(s['family']==a and int(s['index'])==i for s in loci[b,g,ct,int(r['index'])])
 res.append((g,tax[g],ct,i,g in car[b],*flags(rows),len(rows)==9))
with open(out/'loci.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow('genome taxon contig index both linked label full'.split());w.writerows(sorted(res))
assert set(r[0] for r in res)==car[a]
for t in ['all']+sorted(set(r[1] for r in res)):
 sub=[r for r in res if t=='all' or r[1]==t]
 gs={r[0] for r in sub}
 both,link,label=[{r[0] for r in sub if r[j]} for j in (4,5,6)]
 missing={r[0] for r in sub if not r[7]}
 print(t,len(gs),len(both),len(link),len(label),len(link|missing),len(gs-missing),len(link-missing))
