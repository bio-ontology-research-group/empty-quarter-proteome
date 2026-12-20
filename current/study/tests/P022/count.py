from pathlib import Path
import gzip,csv,sys
from collections import Counter,defaultdict
print(sys.version)
s=Path('../analysis/sorting_draft')
ids={'V39PRr2__single_SemiBin_109::V39PRr2_488466_10':'485','V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33':'4212'}
def same(g,i):
 a=g[0]['strand']
 b=g.get(i if a=='+' else -i,{})
 return b if b.get('strand')==a else {}
assert same({0:dict(strand='-'),-1:dict(strand='-')},1)
assert not same({0:dict(strand='-'),-1:dict(strand='+'),1:dict(strand='-')},1)
def rows(p):
 return csv.DictReader(gzip.open(p,'rt') if p.suffix=='.gz' else open(p),delimiter='\t')
groups=defaultdict(dict)
for p in ['loci_three_families_genes','shortlist/shortlist_loci_genes']:
 for r in rows(s/'results'/(p+'.tsv.gz')):
  if r['focal_family'] not in ids:continue
  k=ids[r['focal_family']],r['genome'],r['contig'],r['focal_index']
  i=int(r['index'])-int(k[-1])
  assert int(r['offset'])==i
  assert groups[k].setdefault(i,r)==r
 print(p,Counter(k[0] for k in groups))
a={same(g,1).get('family') for g in groups.values()}
# shifted header per sorting_draft final_review_audit.py
ko={r['og']:r['cog'] for r in rows(s/'inputs/og_annot.tsv.gz') if r['og'] in a}
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in rows(s/'inputs/taxonomy_r232.tsv')}
car={}
for line in gzip.open(s/'inputs/og_by_species.tsv.gz','rt'):
 if line.startswith(tuple(ids)):
  f,_,x=line.strip().split('\t')
  car[ids[f]]=set(x.split(','))
out=[]
for (f,m,c,i),g in groups.items():
 assert ids[g[0]['family']]==f
 d=same(g,1)
 out.append(dict(marker=f,genome=m,order=tax[m],gene=g[0]['gene'],up=same(g,-1).get('pfam'),down=d.get('gene'),family=d.get('family'),domain=d.get('pfam'),geneKO=d.get('ko'),familyKO=ko.get(d.get('family')),product=d.get('product')))
with open('tests/P022/census.tsv','w') as t:
 w=csv.DictWriter(t,fieldnames=out[0],delimiter='\t')
 w.writeheader();w.writerows(out)
for f in ids.values():
 r=[x for x in out if x['marker']==f]
 assert {x['genome'] for x in r}==car[f]
 ss=[x for x in r if x['domain']=='SSF']
 j=[x for x in ss if x['up']=='LytTR,Response_reg']
 print(f,len(r),len(car[f]),len(ss),len(j))
 for sub in [r,ss,j]:
  print(Counter((x['geneKO'],x['familyKO']) for x in sub),Counter(x['family'] for x in sub).most_common(4))
both=car['485']&car['4212']
print(len(both),Counter(tax[m] for m in both))
assert all(x=='-' or x.startswith('ko:') for x in ko.values())
for m in sorted(both):
 print(m,tax[m],[(x['marker'],x['geneKO'],x['family']) for x in out if x['genome']==m])
