import gzip,csv,collections
from Bio import SeqIO
pool=collections.defaultdict(dict)
ds=set()
for line in gzip.open('../../../analysis/sorting_draft/inputs/og_annot.tsv.gz','rt'):
 r=line.split('\t')
 if 'Ald_Xan_dh_C' in r[5]:ds.add(r[0])
seq={}
for p in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
 if not p.seq: fam=p.id
 else:
  s=str(p.seq)
  seq[p.id]=s
  if fam in ds and 'partial=00' in p.description and len(s)>=600 and set(s)<=set('ACDEFGHIKLMNPQRSTVWY'):pool[p.id.split('::')[0]][p.id]=len(s)
def motif(s):
 return ('I' if any(a+'Y'+x+'CS'+b+'R' in s for a in 'AS' for x in set(s) for b in 'FL') else 'II' if 'AYRGAGR' in s else '?')
for file in ('diag0.tsv','diag1.tsv'):
 rows=list(csv.DictReader(open(file),delimiter='\t'))
 forbidden=set()
 for r in rows:
  x,i=r['middle'].rsplit('_',1)
  forbidden.update(x+'_'+str(j) for j in range(int(i)-10,int(i)+11))
 total=collections.Counter()
 for r in rows:
  if r['status']!='ok' or r['copies']!='1':continue
  assert motif(seq[r['large']])=='?'
  g=r['middle'].split('::')[0]
  opts=sorted((abs(n-len(seq[r['large']])),k) for k,n in pool[g].items() if k not in forbidden)
  c=opts[0][1] if opts else '-'
  if c!=r['control']:print('different',g,c,r['control'])
  if c!='-':total[motif(seq[c])]+=1
 print(file,total)
