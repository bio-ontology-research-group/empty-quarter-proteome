def tail(s):return ('C' in s[-50:], 'GC' in s[-50:])
assert tail('A'*100+'GC'+'A'*48)==(True,True) and tail('GC'+'A'*50)==(False,False)
core={l.split()[1] for l in open('hits') if int(l.split()[3])>=70}
assert 's0' in core and not any(k.startswith('r') for k in core)
hits={(x[0],x[3]):'-'.join(x[17:19]) for l in open('dom') if not l.startswith('#') for x in [l.split()]}
import gzip,csv,re
from Bio import SeqIO
from collections import Counter,defaultdict
d='../../../analysis/sorting_draft/'
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(";") for r in csv.DictReader(open(d+'inputs/taxonomy_r232.tsv'),delimiter='\t')}
fam=open('ids').read().strip()
with gzip.open(d+'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 rows=[r for r in csv.DictReader(f,delimiter='\t') if r['focal_family']==fam and r['offset']=='0']
genes={r['gene']:r for r in rows}
assert len(rows)==len(genes)==368
with gzip.open('members.gz','rt') as f,open('calls.tsv','w') as out:
 assert next(f).strip()=='>'+fam
 print('id genome phylum order sequence partial complete product core C GC DUF MYXO tail'.replace(' ','\t'),file=out)
 for i,r in enumerate(SeqIO.parse(f,'fasta')):
  k='s'+str(i)
  t=genes.pop(r.id)
  _,lo,hi,strand,attrs=r.description.split(' # ')
  assert (lo,hi)==(t['start'],t['end'])
  s=str(r.seq);p=re.search('partial=(..)',attrs)[1];n=len(s)
  ok=p=='00' and not set(s)-set('ACDEFGHIKLMNPQRSTVWY')
  if ok: assert int(hi)-int(lo)+1==3*(n+1)
  g=t['genome'];a=tax[g]
  print(r.id,g,a[1],a[3],s,p,ok,t['product'],k in core,*tail(s),hits.get((k,'DUF2867'),''),hits.get((k,'MYXO-CTERM'),''),s[-50:],sep='\t',file=out)
assert not genes
rows=list(csv.DictReader(open('calls.tsv'),delimiter='\t'))
print(Counter(r['partial'] for r in rows))
for group in [True,False,None]:
 a=[r for r in rows if r['complete']=='True' and (group==None or (r['phylum']=='p__Actinomycetota')==group)]
 print(group,len(a),len(set(r['sequence'] for r in a)),Counter(r['core'] for r in a))
 for p in sorted(set(r['product'] for r in a)):
  b=[r for r in a if r['product']==p]
  print(p,len(b),*[sum(r[k]=='True' for r in b) for k in ('core','C','GC')],*[sum(bool(r[k]) for r in b) for k in ('DUF','MYXO')])
 print(Counter(r['order'] for r in a if r['C']==r['core']=='True'))
