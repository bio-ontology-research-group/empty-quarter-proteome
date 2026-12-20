from Bio import SeqIO,AlignIO
from collections import Counter,defaultdict
import csv,gzip
T={r['genome']:r for r in csv.DictReader(open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
seq={s.id:s for s in SeqIO.parse(gzip.open('../members.gz','rt'),'fasta') if len(s)}
g=defaultdict(list)
complete=set()
for k,s in seq.items():
 if 'partial=00' in s.description and set(str(s.seq).rstrip('*'))<=set('ACDEFGHIKLMNPQRSTVWY'):
  complete.add(k)
  t=T[k.split('::')[0]]
  o=t['canonical_gtdb_r232_classification'].split(';')[3][3:]
  if o:g[o].append((5*float(t['contamination'])-float(t['checkm_completeness']),k))
pick={min(x)[1] for x in g.values()}
rows={r['id']:r for r in csv.DictReader(open('../calls.tsv'),delimiter='\t') if r['rev']=='0'}
assert pick=={k for k in rows if rows[k]['pick']=='1'}
a={s.id:str(s.seq) for s in SeqIO.parse('../joint.aln','fasta')}
for k,s in seq.items():assert str(s.seq).rstrip('*')==a[k].replace('-','')
def ref(id,sites):
 n=[int(l[22:26]) for l in open('../'+id+'.pdb') if l.startswith('ATOM') and l[21]=='A' and l[12:16].strip()=='CA' and l[16] in ' A']
 return [[j for j,x in enumerate(a[id]) if x!='-'][n.index(site)] for site in sites]
ix=ref('5HA8',[13,78,111])
assert ix==ref('1NF9',[38,122,155])
print(ix)
def profile(path):
 d=AlignIO.read('../'+path+'.sto','stockholm')
 ix=[j for j,x in enumerate(d.column_annotations['reference_annotation']) if x=='x']
 return {s.id:[(s.seq[ix[r-1]],len(str(s.seq[:ix[r-1]+1]).replace('-','')),s.letter_annotations['posterior_probability'][ix[r-1]] in '89*') for r in [7,90,123]] for s in d if s.id in seq}
b,c=map(profile,['alliso','allmask'])
for sub in [pick,complete,set(seq)]:
 j=ix[1]
 print(len(sub),Counter(''.join(a[k][m] for m in ix) for k in sub),Counter(a[k][j:j+3] for k in sub),Counter(rows[k]['sites'] for k in sub))
 for q,m in enumerate(ix):
  site=Counter()
  for k in sub:
   x,n,h=b[k][q]
   site[(x if h and (x,n,h)==c[k][q] else '?',a[k][m],n==len(a[k][:m+1].replace('-','')))]+=1
  print(q,site)
