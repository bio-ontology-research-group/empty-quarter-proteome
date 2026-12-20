from Bio import SeqIO,AlignIO
from collections import Counter
import csv,subprocess,re,sys,Bio
print(sys.version,Bio.__version__)
p='../P042/'
lines=open(p+'iso.hmm').readlines()
for c in [119,123]:
 j=28+3*(c-1)
 t=lines[j].split()
 assert int(t[0])==c
 lines[j]=' '.join([t[0]]+lines[25].split()[1:]+t[21:])+'\n'
open('masked.hmm','w').writelines(lines)
def align(model,fn):
 with open('a.sto','w') as f:subprocess.run(['hmmalign',model,fn],stdout=f,check=True)
 a=AlignIO.read('a.sto','stockholm')
 ix=[j for j,x in enumerate(a.column_annotations['reference_annotation']) if x=='x']
 return {r.id:[(str(r.seq[j]),sum(x.isalpha() for x in str(r.seq[:j+1])),r.letter_annotations['posterior_probability'][j]) for j in (ix[118],ix[122])] for r in a}
models=[p+'iso.hmm','masked.hmm']
for model in models:
 a=align(model,p+'refs.fa')
 for i,w in [('5HA8','QC'),('1NF9','YG')]:
  print(i,a[i])
  assert ''.join(x[0] for x in a[i])==w
assert not any(l.startswith('rev') for l in open(p+'all.dom'))
print('pilot passed')
if len(sys.argv)==1:quit()
a,b=[align(m,p+'joint.fa') for m in models]
ma={r.id:str(r.seq) for r in SeqIO.parse(p+'joint.aln','fasta')}
ix=[j for j,x in enumerate(ma['5HA8']) if x!='-']
rows=[]
with open('calls.tsv','w') as f:
 for r in csv.DictReader(open(p+'calls.tsv'),delimiter='\t'):
  if r['rev']!='0' or r['complete']!='1':continue
  i=r['id'];s=ma[i]
  pos=[len(s[:ix[k]+1].replace('-','')) for k in (103,107)]
  ok=pos[1]-pos[0]==4 and all(z==n and pp in '89*' and x==s[ix[k]] and x.isupper() for m in (a,b) for (x,z,pp),n,k in zip(m[i],pos,(103,107)))
  raw=s.replace('-','')
  motif=raw[pos[0]-1:pos[1]] if ok else '?'
  row=(i,r['order'],r['pick'],motif,*(int(bool(re.search('Q...C',t))) for t in (raw,raw[::-1])))
  rows.append(row);print(*row,sep='\t',file=f)
for g in [[r for r in rows if r[2]=='1'],rows]:
 print(len(g),Counter(r[3][0]+r[3][-1] for r in g),Counter(r[3] for r in g).most_common(8),sum(r[4] for r in g),sum(r[5] for r in g))
 if len(g)==39:
  v=[sum(x[3][0]=='Q' and x[3][-1]=='C' for x in g if x[1]!=r[1]) for r in g]
  print(min(v),max(v))
