import csv, collections, gzip
from Bio import SeqIO
from pathlib import Path
src=Path('../../../../analysis/sorting_draft')
order={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open(src/'inputs/taxonomy_r232.tsv'),delimiter='\t')}
seq=SeqIO.to_dict(SeqIO.parse(gzip.open('../../P216/panel.gz','rt'),'fasta'))
R='::F33PRr1_1456961_16'
F='::F27Dr1_263647_7'
loc={}
for r in csv.DictReader(open('../../P210/loci'),delimiter='\t'):
 key=r['genome'],r['contig'],int(r['index'])
 assert loc.setdefault(key,r['gene'])==r['gene']
 loc[key]=r['gene']
 loc[r['gene']]=r
def paired(strand,up):
 return bool(up and up['strand']==strand and up['family'].endswith(R))
assert paired('-',dict(strand='-',family=R)) and not paired('-',dict(strand='+',family=R))
allF=collections.defaultdict(list)
direct=set()
good={}
for x,s in seq.items():
 r=loc[x]
 assert r['family'].endswith(F)
 g,c,i=r['genome'],r['contig'],int(r['index'])
 allF[g].append(x)
 if paired(r['strand'],loc.get(loc.get((g,c,i+(1 if r['strand']=='-' else -1))))):direct.add(x)
 a=str(s.seq).removesuffix('*')
 bp=int(r['end'])-int(r['start'])+1
 if 'partial=00' in s.description and '*' not in a and abs(3*len(a)-bp)<=3 and (g,c,i+1) in loc and (g,c,i-1) in loc:good[x]=len(a)
print(len(seq),len(allF),len(direct))
assert len(direct)==252
hits=collections.defaultdict(list)
for row in open('../../P217/dom'):
 if row.startswith('#'):continue
 f=row.split()
 b,e=map(int,f[17:19])
 if int(f[16])-int(f[15])>=50 and 5*b>3*int(f[2]):hits[f[0]].append((b,e))
assert not any(k.startswith('rev_') for k in hits)
def double(x):
 h=hits[x]
 return bool(h and max(b for b,e in h)>min(e for b,e in h))
n=collections.Counter()
with open('matched.tsv','w') as fout:
 for g,f in allF.items():
  if len(f)<2:continue
  n['multiple']+=1
  if len(set(f)&direct)!=1:continue
  n['unique_pair']+=1
  if len(order[g])<=3:continue
  n['named']+=1
  x,=set(f)&direct
  if x not in good:continue
  n['good_focal']+=1
  options=[(abs(good[y]-good[x]),y) for y in f if y!=x and y in good]
  if not options:continue
  n['good_control']+=1
  d,y=min(options)
  if d*10>good[x]:continue
  print(g,order[g],*sorted([x,y]),int(double(x)!=double(y)),file=fout,sep='\t')
print(n)
m=[l.split() for l in open('matched.tsv')]
for rows in [m,[r for r in m if r[-1]=='1']]:print(len(rows),len(set(r[1] for r in rows)))
