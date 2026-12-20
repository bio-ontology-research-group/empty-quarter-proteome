"""Run from project root, python3 tests/P279/independent/check.py"""
import csv, gzip, collections, pathlib, sys
dest=pathlib.Path(__file__).parent
assert (dest.parent/'freeze').is_file()
base=pathlib.Path('../analysis/sorting_draft')
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open(base/'inputs/taxonomy_r232.tsv'),delimiter='\t')}
a='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
b='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
src=base/'results/shortlist/shortlist_loci_genes.tsv.gz'
locus=collections.defaultdict(dict)
copies=collections.Counter()
with gzip.open(src,'rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  family=r['focal_family']
  if family not in (a,b): continue
  g=r['genome']
  i=int(r['index'])
  if i==int(r['focal_index']):
   assert r['family']==family
   copies[g,family]+=1
  if family==a:
   group=locus[g,r['contig'],int(r['focal_index'])]
   assert i not in group
   group[i]=r
print(sys.version)
print('focals',[(f,sum(v for (g,t),v in copies.items() if f==t)) for f in [a,b]])
cnt=collections.defaultdict(collections.Counter)
with (dest/'details.tsv').open('w') as stream:
 out=csv.writer(stream,delimiter='\t',lineterminator='\n')
 out.writerow('order genome strand first second third last second_family third_family second_length_nt gap12 gap23 gap34'.split())
 for (g,c,i),h in sorted(locus.items()):
  if copies[g,a]!=1 or copies[g,b]!=1:continue
  sign=h[i]['strand']
  step={'+':1,'-':-1}[sign]
  if h.get(i+3*step,{}).get('family')!=b:continue
  block=[h[i+step*j] for j in range(4)]
  assert all(r['strand']==sign for r in block)
  second=block[1]
  counts=cnt[tax[g]]
  counts[second['family']]+=1
  gaps=[max(int(s['start']),int(t['start']))-min(int(s['end']),int(t['end']))-1 for s,t in zip(block,block[1:])]
  out.writerow([tax[g],g,sign,*[r['gene'] for r in block],second['family'],block[2]['family'],int(second['end'])-int(second['start'])+1,*gaps])
for order in sorted(cnt): print(order,cnt[order])
