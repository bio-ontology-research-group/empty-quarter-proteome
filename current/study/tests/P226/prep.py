import pandas as pd,random,gzip,re,sys,Bio
from Bio.SeqIO.FastaIO import SimpleFastaParser
print(sys.version,Bio.__version__,pd.__version__)
a=pd.read_table('../P198/species.tsv',index_col='mag')
b=pd.read_table('../P198/results.tsv',index_col='gene')
b=b[b.mag.isin(a.index)].sort_index()
assert len(a)==224 and len(b)==100 and b.mag.nunique()==81 and not b.close.any()
seq=dict(SimpleFastaParser(open('../P198/hits.fa')))
starts={}
with gzip.open('../P198/members.gz','rt') as f:
 for h,x in SimpleFastaParser(f):
  i=h.split()[0]
  if i not in b.index: continue
  assert i not in starts and 'partial=00' in h and seq[i]==x.removesuffix('*') and seq[i].startswith('M') and not set(seq[i])-set('ACDEFGHIKLMNPQRSTVWY'),h
  starts[i]=re.search('start_type=([^;]+)',h)[1]
assert len(starts)==100
dom=[l.split() for l in open('../P198/confirm.dom') if not l.startswith('#')]
b['codon']=pd.Series(starts)
for k in (1,80):
 b['start'+str(k)]=[min(int(r[17]) for r in dom if r[0]==i and int(r[18])-int(r[17])+1>=k) for i in b.index]
print(b.codon.value_counts())
b.to_csv('inputs.tsv',sep='\t')
rng=random.Random(226)
with open('target.fa','w') as f:
 for i in b.index:
  x=seq[i]
  print('>'+i,x,'>rev'+i,x[0]+x[1:][::-1],sep='\n',file=f)
  for t in range(20):
   y=list(x)
   for j in range(1,41,5):
    u=y[j:j+5];rng.shuffle(u);y[j:j+5]=u
   print(f'>s{t}_{i}',''.join(y),sep='\n',file=f)
