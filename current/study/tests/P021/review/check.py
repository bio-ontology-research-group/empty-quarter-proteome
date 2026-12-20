from pathlib import Path
import gzip,csv,sys,hashlib
base=Path(__file__).resolve().parent
src=base.parents[1]/'P020/members.gz'
data=base.parents[3]/'analysis/sorting_draft'
print(sys.version,hashlib.sha256(src.read_bytes()).hexdigest())
def count(s):
 t=s[-50:]
 scores=[sum(t[i:i+19].count(x) for x in 'AVILMFWY') for i in range(32)]
 m=max(scores)
 best=[i for i,v in enumerate(scores) if v==m]
 hits=[m>=12 and 'PW' in t[i+7:i+13] for i in best]
 return dict(score=m,start=best[0],anchor=m>=12,pair='PW' in t,registered=hits[0],tie=len(best)>1,unstable=len(set(hits))>1)
with gzip.open(src,'rt') as f:
 fam=next(f).strip()[1:]
 records=f.read().strip().split('>')[1:]
rep=records[0].splitlines()[1]
assert records[0].startswith(fam+' ') and count(rep)['score']==14 and count(rep)['registered'] and rep[-50:].index('PW')-count(rep)['start']==9
assert not count(rep.replace('PW','PA'))['pair']
with gzip.open(data/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 labels={r['gene']:r['product'] for r in csv.DictReader(f,delimiter='\t') if r['offset']=='0' and r['focal_family']==fam}
with open(data/'inputs/taxonomy_r232.tsv') as f:
 orders={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(f,delimiter='\t')}
rows=[]
for record in records:
 h,*lines=record.splitlines()
 gene,l,r,_,attr=h.split(' # ')
 s=''.join(lines)
 product=labels.pop(gene)
 if 'partial=00;' not in attr or set(s)-set('ACDEFGHIKLMNPQRSTVWY'): continue
 assert int(r)-int(l)+1==3*(len(s)+1) and len(s)>=50
 genome=gene.split('::')[0]
 rows.append(dict(gene=gene,order=orders[genome],label=product,seq=s,**count(s)))
assert not labels
with open(base/'counts.tsv','w') as f:
 writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t')
 writer.writeheader()
 writer.writerows(rows)
print(len(records),'input')
print('group total unique anchor pair registered tied unstable')
for key in [None,'order','label','registered']:
 for group in sorted({r.get(key,'all') for r in rows}):
  a=[r for r in rows if r.get(key,'all')==group]
  print(group,len(a),len(set(r['seq'] for r in a)),*[sum(r[k] for r in a) for k in ['anchor','pair','registered','tie','unstable']])
