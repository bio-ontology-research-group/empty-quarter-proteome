import csv,gzip,sys,collections as c
from pathlib import Path
p=Path('../analysis/sorting_draft')
out=Path('tests/P035')
a="51PRr2__self_SemiBin_8::51PRr2_198026_10"
b="62PRr2__single_SemiBin_129::62PRr2_1463652_1"
def flags(rows):
 return (any(r['family']==b for r in rows),any('DUF892' in r['pfam'].split(',') for r in rows))
assert flags([dict(family=b,pfam='-')])==(True,False)
assert flags([dict(family='other',pfam='DUF892')])==(False,True)
print(sys.version,'toy passed')
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open(p/'inputs/taxonomy_r232.tsv'),delimiter='\t')}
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
both=car[a]&car[b]
print('shared orders',c.Counter(tax[g] for g in both))
rows=[]
for (t,g,ct,i),rr in sorted(loci.items()):
 d={int(r['offset']):r for r in rr}
 assert d[0]['family']==t and len(d)==len(rr) and all(abs(j)==abs(int(r['index'])-i) for j,r in d.items())
 near=[r for j,r in d.items() if abs(j)==1]
 pf=flags(near)[1]
 prod=any('DUF892' in r['product'] for r in near)
 rows.append([t,g,tax[g],ct,i,int(g in both),*map(int,[pf,prod,pf or prod,flags([r for j,r in d.items() if 0<abs(j)<=2])[1],len(near)<2,any(j and r['family'] in (a,b) for j,r in d.items())])])
with open(out/'loci.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow('family genome order contig index both pf prod union pf2 edge nearby'.split());w.writerows(rows)
for t in (a,b):
 sub=[r for r in rows if r[0]==t]
 assert {r[1] for r in sub}==car[t]
 print(t,len(sub),len(set(r[2] for r in sub)))
 for j in range(6,12):
  s=[r for r in sub if r[j]]
  print(j,len(s),len({r[1] for r in s}),len({r[2] for r in s}),len({r[1] for r in sub if r[j] or r[10]}))
 print('both',[(r[1],r[2],r[6:]) for r in sub if r[5]])
 print(c.Counter((r['pfam'],r['product']) for k,d in loci.items() if k[0]==t for r in d if abs(int(r['offset']))==1 and 'DUF892' in str(r)))
