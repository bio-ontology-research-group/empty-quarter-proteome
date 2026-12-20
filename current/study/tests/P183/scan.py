import re,gzip,csv,sys,Bio
from Bio import SeqIO
print(sys.version,Bio.__version__)
def scan(s):
 return [m.start()+8 for m in re.finditer('(?=P...[TS]..C)',s)]
assert scan('PAAATAACPAAASAAC')==[8,16] and not scan('PAAAAAAC')
assert not scan(str(list(SeqIO.parse('../P182/refs.fa','fasta'))[-1].seq))
for u,i in [('Q06830',52),('P30044',100),('P30041',47)]:
 s=str(SeqIO.read('../../literature/P183/'+u+'.txt','swiss').seq)
 print(u,i,s[i-8:i],scan(s))
 assert i in scan(s)
def rows(p): return csv.DictReader(open(p),delimiter='\t')
target={r['gene']:r for r in rows('../P059/loci') if r['product']=='Peroxiredoxin' and 'dsre' in r['desc'].lower()}
assert len(target)==16 and len({r['family'] for r in target.values()})==1
sites={r['gene']:r for r in rows('../P182/sites.tsv')}
seq={}
for a in SeqIO.parse(gzip.open('../P178/members.gz','rt'),'fasta'):
 if a.id in target:
  s=str(a.seq).removesuffix('*')
  r=target[a.id]
  assert len(s)*3 in [int(r['end'])-int(r['start'])+1,int(r['end'])-int(r['start'])-2]
  val=(s,'partial=00' in a.description and set(s)<=set('ACDEFGHIKLMNPQRSTVWY'))
  assert seq.setdefault(a.id,val)==val
assert seq.keys()==target.keys()
assert sum(v for s,v in seq.values())>=10 and sum(v and g in sites for g,(s,v) in seq.items())>=8
with open('results.tsv','w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n')
 w.writerow('gene complete length order site window flank_hits hits reversed'.split())
 for g,(s,v) in sorted(seq.items()):
  r=sites.get(g,{})
  i=int(r.get('site',0))
  if i:assert s[i-1]=='C' and r['near']=='True'
  w.writerow([g,v,len(s),r.get('order','-'),i,s[i-8:i] if i else '-',int(s[i-8]=='P')+int(s[i-4] in 'TS') if i else '-',scan(s),scan(s[::-1])])
