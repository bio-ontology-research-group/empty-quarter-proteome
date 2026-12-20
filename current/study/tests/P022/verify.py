import csv,gzip,collections
from pathlib import Path
p=Path('../analysis/sorting_draft/results/loci_three_families_genes.tsv.gz')
g=collections.defaultdict(dict)
for x in csv.DictReader(gzip.open(p,'rt'),delimiter='\t'):
 g[x['focal_family'],x['genome'],x['contig'],x['focal_index']][int(x['offset'])]=x
counts=collections.Counter()
hosts=collections.defaultdict(set)
fam=collections.defaultdict(set)
for (f,m,c,i),a in g.items():
 s=a[0]['strand']
 d=1 if s=='+' else -1
 def dom(j):
  b=a.get(j*d,{})
  return b.get('pfam') if b.get('strand')==s else None
 counts[f]+=1
 hosts[f].add(m)
 if dom(1)=='SSF':
  counts[f,'SSF']+=1
  counts[f,'KO']+=a[d]['ko']=='ko:K14393'
  fam[f].add(a[d]['family'])
  counts[f,'reg']+=dom(-1)=='LytTR,Response_reg'
 if (dom(-1),dom(1),dom(2))==('PepSY_TM_like_2','DUF4198','ApbE'):counts[f,'quartet']+=1
for f in hosts:print(f,counts[f],len(hosts[f]),counts[f,'SSF'],counts[f,'KO'],counts[f,'reg'],len(fam[f]),counts[f,'quartet'])
a,b=sorted(f for f in fam if fam[f])
assert fam[a].isdisjoint(fam[b])
print('dual',len(hosts[a]&hosts[b]))
