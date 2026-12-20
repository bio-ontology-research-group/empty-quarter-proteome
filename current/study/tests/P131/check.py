# from tests/P046
import os,sys,csv,gzip,collections
sys.path.insert(0,os.getcwd())
from cached import *
ids={y:x for x,y in map(str.split,open('ids'))}
n=collections.Counter(ids.values())
data={r['gene']:r for r in csv.DictReader(open('../P131/results.tsv'),delimiter='\t')}
seqs={r.id:str(r.seq) for r in SeqIO.parse(gzip.open('members.gz','rt'),'fasta') if 'partial=00' in r.description and set(r.seq)<=set('ACDEFGHIKLMNPQRSTVWY')}
assert seqs.keys()==data.keys()
def place(s,r,i):
 h=al.align(r[:i-60]+'X'+r[i-59:i]+'X'+r[i+1:],s)[0]
 z={int(u):int(v) for u,v in h.indices.T if min(u,v)>=0}
 if h.score>=150 and len(z)>=250 and sum(r[j]==s[z[j]] for j in range(i-10,i+11) if i!=j and j in z)>=4:return z.get(i)
def verify(k,s,msa,expected):
 assert msa.replace('-','')==s
 p=place(s,g,124);q=place(s,a,129)
 v=s[p] if p!=None and p==q and msa[524]!='-' and p==524-msa[:524].count('-') else '-'
 assert v==expected
 return v
c=collections.Counter()
for r in SeqIO.parse('all.aln','fasta'):
 k=r.id
 if k not in data:continue
 assert n[ids[k]]==int(data[k]['copies'])
 v=verify(k,seqs[k],str(r.seq).upper(),data[k]['aa'])
 if n[ids[k]]==1:c[v]+=1
 if v=='C':
  print(data[k])
  try:verify(k,seqs[k],str(r.seq).upper(),'V')
  except AssertionError:print('planted error detected')
  else:raise ValueError()
print(len(data),sum(c.values()),c)
