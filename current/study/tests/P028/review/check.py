from pathlib import Path
import csv,gzip,collections
here=Path(__file__).resolve().parent
prior=here.parents[1]/'P027'
data=here.parents[3]/'analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz'
short=prior.joinpath('ids').read_text().splitlines()[0]
target='V11Sr2__single_SemiBin_17::V11Sr2_725770_33'
def rows(f):return csv.DictReader(f,delimiter='\t')
sp={r['genome']:r for r in rows((prior/'span.tsv').open())}
calls={r['g']:r for r in rows((prior/'calls.tsv').open()) if r['f']=='M14' and r['primary']=='1'}
loci=collections.defaultdict(dict)
all_loci=collections.defaultdict(dict)
with gzip.open(data,'rt') as f:
 for r in rows(f):
  if r['focal_family']!=short: continue
  all_loci[r['genome'],r['contig'],r['focal_index']][int(r['offset'])]=r
  if r['genome'] not in calls: continue
  g=r['genome']
  if calls[g]['gene']!=g+'::'+r['contig']+'_'+r['focal_index']: continue
  i=int(r['index'])-int(r['focal_index'])
  assert i==int(r['offset']) and i not in loci[g]
  loci[g][i]=r
members=here.parent/'members.gz'
copies=collections.Counter()
complete={}
have=members.exists()
if have:
 with gzip.open(members,'rt') as f:
  for line in f:
   if line.startswith('>'):
    if ' # ' not in line: family=line[1:].strip()
    elif family==target:
     gene=line.split()[0][1:]
     copies[gene.split('::')[0]]+=1
     complete[gene]='partial=00' in line
   elif family==target:
    complete[gene] &= set(line.strip().rstrip('*'))<=set('ACDEFGHIKLMNPQRSTVWY')
counts=collections.Counter()
families=set()
for window in all_loci.values():
 a=window[0]
 b=window.get(1 if a['strand']=='+' else -1,{})
 ann='SPW' in b.get('pfam','').split(',')
 if ann: families.add(b['family'])
 if ann and b['pfam']!='SPW': print(b['gene'],b['family'],b['pfam'])
 counts.update(total=1,missing=int(not b),V11=b.get('family')==target,SPW=ann,sameSPW=ann and b['strand']==a['strand'])
print(counts,len(families),'annotated families')
stats=collections.defaultdict(collections.Counter)
orders={}
with (here/'neighbours.tsv').open('w') as f:
 w=csv.writer(f,delimiter='\t')
 w.writerow('genome order next same_V11 SPW gap eligible'.split())
 for g in sorted(calls):
  a=loci[g][0]
  assert a['gene']==calls[g]['gene']
  d=1 if a['strand']=='+' else -1
  b=loci[g].get(d,{})
  gene=b.get('gene','-')
  same=b.get('strand')==a['strand']
  match=b.get('family')==target
  annotated='SPW' in b.get('pfam','').split(',')
  gap=(int(b['start'])-int(a['end'])-1 if d==1 else int(a['start'])-int(b['end'])-1) if b else None
  ok=g in sp and sp[g]['ok']=='1' and min(int(sp[g][k]) for k in ('left','tail'))>=60
  o=calls[g]['order']
  eligible=bool(ok and same and match and complete.get(gene) and copies[g]==1 and o)
  if eligible: orders.setdefault(o,g)
  for s in ['primary']+(['pair'] if g in sp else [])+(['span'] if ok else []):
   stats[s].update(total=1,missing=int(not b),V11=match,sameV=same and match,SPW=annotated,both=match and annotated,sameSPW=annotated and same)
   if have:stats[s]['eligible']+=eligible
  if g in sp:w.writerow([g,o,gene,same and match,annotated,gap,eligible if have else 'unchecked'])
print(dict(stats),orders)
