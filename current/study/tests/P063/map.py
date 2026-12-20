from surface import *
import subprocess,csv,gzip
from Bio import SeqIO
rows={r['gene']:r['order'] for r in csv.DictReader(open('../P062/results.tsv'),delimiter='\t') if r['use']==r['pair']=='True'}
seq={r.id:str(r.seq) for r in SeqIO.parse(gzip.open('../P044/members.gz','rt'),'fasta') if r.seq and r.id in rows}
assert len(seq)==len(rows)==16
with open('query.fa','w') as f:
 for k,v in sorted(seq.items()):print('>'+k,v,sep='\n',file=f)
subprocess.run('hmmbuild --amino --hand --seed 63 ref.hmm ref.sto > build.log && hmmalign --outformat A2M ref.hmm query.fa > query.a2m',shell=True,check=True)
good=set()
with open('coverage.tsv','w') as f:
 for r in SeqIO.parse('query.a2m','fasta'):
  q=str(r.seq)
  assert q.replace('-','').replace('.','').upper()==seq[r.id]
  pos=-1; mp=[]
  for z in q:
   if z.isalpha():pos+=1
   if z.isupper() or z=='-':mp.append(pos if z!='-' else -10)
  assert len(mp)==len(s)
  ai,aj=al.align(s,seq[r.id])[0].indices
  g=dict(zip(ai,aj))
  count=[sum(1 for i in col if g[i]>=0 and abs(mp[i]-g[i])<=1) for col in zip(*pairs)]
  print(r.id,rows[r.id],*count,sep='\t',file=f)
  if min(count)>=.8*len(pairs):good.add(rows[r.id])
print('eligible orders',good)
