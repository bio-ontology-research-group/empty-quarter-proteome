import gzip,csv,re
from Bio import SeqIO
from collections import Counter,defaultdict
d='../../../analysis/sorting_draft/'
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[1] for r in csv.DictReader(open(d+'inputs/taxonomy_r232.tsv'),delimiter='\t')}
seq={str(r.seq):r.id for r in SeqIO.parse('panel.fa','fasta') if re.fullmatch('s[0-9]+',r.id)}
hits={}
for line in open('panel.dom'):
 if line.startswith('#'):continue
 a=line.split()
 if a[0].startswith('sp|'):continue
 assert a[3]=='DUF7990' and not a[0].startswith('r') and a[0] not in hits
 hits[a[0]]=tuple(map(int,a[17:19]))
fam=open('ids').read().strip()
with gzip.open(d+'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 rows=[r for r in csv.DictReader(f,delimiter='\t') if r['focal_family']==fam and r['offset']=='0']
genes={r['gene']:r for r in rows}
assert len(rows)==len(genes)
groups=defaultdict(list)
with gzip.open('members.gz','rt') as f,open('calls.tsv','w') as out:
 assert next(f).strip()=='>'+fam
 print('gene','genome','phylum','seq','length','partial','CC','start','end','flank','product',sep='\t',file=out)
 for r in SeqIO.parse(f,'fasta'):
  t=genes.pop(r.id)
  _,lo,hi,strand,attrs=r.description.split(' # ')
  assert (lo,hi)==(t['start'],t['end'])
  s=str(r.seq);p=re.search('partial=(..)',attrs)[1];k=seq[s];n=len(s)
  ok=p=='00' and not set(s)-set('ACDEFGHIKLMNPQRSTVWY')
  if ok: assert int(hi)-int(lo)+1==3*(n+1)
  a,b=hits.get(k,(0,0)); flank=max(a-1,n-b) if b else None
  row=[r.id,t['genome'],tax.get(t['genome'],'?'),k,n,p,s.endswith('CC'),a,b,flank,t['product']]
  print(*row,sep='\t',file=out)
  groups[ok].append(row)
print('unmapped',len(genes))
for ok,g in groups.items():
 print('eligible',ok,len(g),len(set(r[1] for r in g)),Counter(r[2] for r in g),len(set(r[3] for r in g)),Counter(bool(r[7]) for r in g))
 for prod in sorted(set(r[-1] for r in g)):
  sub=[r for r in g if r[-1]==prod]
  print(prod,len(sub),Counter(r[4] for r in sub),Counter(r[6] for r in sub),max([r[9] for r in sub if r[7]],default=None))
 print('conflicts',[(k,set(r[-1] for r in g if r[3]==k)) for k in seq.values() if len(set(r[-1] for r in g if r[3]==k))>1])
