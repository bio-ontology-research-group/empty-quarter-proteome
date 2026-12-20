import pandas as pd, Bio, gzip, subprocess as sp
from Bio.SeqIO.FastaIO import SimpleFastaParser
from collections import defaultdict
print(pd.__version__,Bio.__version__)
a=pd.read_table('../P198/results.tsv').merge(pd.read_table('../P198/species.tsv'),on='mag',validate='m:1').set_index('gene')
assert len(a)==100 and a.index.is_unique and a.mag.nunique()==81
with open('../P198/hits.fa') as f:s={i:x for i,x in SimpleFastaParser(f) if i in a.index}
with gzip.open('../P198/members.gz','rt') as f:
 assert s=={i.split()[0]:x.removesuffix('*') for i,x in SimpleFastaParser(f) if i.split()[0] in s and 'partial=00' in i}
with open('both.fa','w') as f:
 for i,x in s.items():print('>'+i,x,'>rev'+i,x[::-1],sep='\n',file=f)
def parse(path):
 d=defaultdict(list)
 for l in open(path):
  if l.startswith('#'):continue
  t=l.split();i=t[0];b,e=map(int,t[17:19])
  if e-b>=79 and (i in s or i.startswith('rev')):d[i].append((b,e))
 for i,r in d.items():
  r.sort()
  assert all(x[1]<y[0] for x,y in zip(r,r[1:])),(i,r)
  if i.startswith('rev'):assert len(r)<2
 return d
for n,args in [('ga',['--cut_ga']),('low',['-T','15','--domT','15'])]:
 sp.run(['hmmsearch','--cpu','1','--max',*args,'--domtblout',n+'.dom','../P043/fas.hmm','both.fa'],stdout=sp.DEVNULL,check=True)
 d=parse(n+'.dom')
 print(n,'reverse',sum(i.startswith('rev') for i in d))
 a[n]=[len(d[i]) for i in a.index]
 if n=='ga':g=d
assert all(g[i]==parse('../P198/confirm.dom')[i] for i in s)
print('threshold changes',[(i,g[i],d[i]) for i in s if g[i]!=d[i]])
a['length']=[len(s[i]) for i in a.index]
print(a.ga.value_counts(),sum(a.length>=160))
with open('domains.fa','w') as f:
 owner={}
 for i in s:
  for b,e in g[i]:
   k='d'+str(len(owner));owner[k]=i
   print('>'+k,s[i][b-1:e],sep='\n',file=f)
sp.run(['blastp','-query','domains.fa','-subject','domains.fa','-evalue','0.001','-outfmt','6 qseqid sseqid length gaps evalue','-out','sim'],check=True)
passed=set()
for l in open('sim'):
 q,t,n,h,v=l.split();i,j=owner[q],owner[t]
 if int(n)-int(h)>=50 and float(v)<=.001 and a.at[i,'order']!=a.at[j,'order'] and a.at[i,'cluster']!=a.at[j,'cluster']:passed.add(q)
a['checked']=[all(k in passed for k in owner if owner[k]==i) for i in a.index]
a['spans']=[g[i] for i in a.index]
a.to_csv('results.tsv',sep='\t')
b=a[a.ga>=2]
for z in [b,b[b.checked],b.query('completeness>=90 & contamination<=5')]:
 print(len(z),z[['mag','cluster','family','order']].nunique().to_dict())
 print(z.groupby('order').agg({'cluster':'nunique','mag':'nunique','ga':'size'}))
 print('deletions',[(o,len(z[z.order!=o]),z[z.order!=o].order.nunique()) for o in a.order.unique()])
