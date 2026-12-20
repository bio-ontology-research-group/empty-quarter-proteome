import re,random,gzip,platform
from pathlib import Path
import pandas as pd,Bio
from Bio.SeqUtils.ProtParamData import kd
from Bio import SeqIO
from statistics import mean
from math import sqrt
def score(s):
 a=[round(kd[c]*10) for c in s]
 return max((sum(a[i:i+19]) for i in range(len(a)-18)),default=-999)
def region(s):
 m,=re.finditer('C..CH',s)
 return s[35:m.start()]
def hit(s):return score(s)>=304
def calibrate():
 s='D'*35+'L'*19+'CQQCH'
 assert hit(region(s)) and not hit(region(s[1:])) and not hit(region(s.replace('L','E')))
 base=Path('../../literature/P122')
 bad=set((base/'blacklist').read_text().splitlines())
 ctr=[]
 for f in ['alpha','signalp']:
  it=iter((base/(f+'.fasta')).read_text().splitlines())
  out=[]
  for k,s,t in zip(it,it,it):
   if k in bad or len(s)<87 or set(s)-kd.keys(): continue
   if k.startswith(('>6xkw_o|','>P00150|')):
    ctr.append(hit(region(s)))
    print(k,len(region(s)),ctr[-1])
   if (f=='alpha' and any(45<=(m.start()+1+m.end())/2<=78 for m in re.finditer('H+|h+',t))) or (f=='signalp' and '|SP|' in k):
    out.append(hit(s[35:87]))
  print(f,sum(out),len(out),mean(out))
  assert len(out)>=20 and (mean(out)>=.4 if f=='alpha' else mean(out)<=.1)
 assert ctr==[False,False]
def ci(k,n):
 z=1.96
 return [(k+z*z/2+i*z*sqrt(k*(1-k/n)+z*z/4))/(n+z*z) for i in [-1,1]]
if __name__=='__main__':
 print(platform.python_version(),Bio.__version__,pd.__version__)
 calibrate()
 rng=random.Random(285)
 with gzip.open('../P044/members.gz','rt') as h:
  next(h)
  seq={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(h,'fasta')}
 d=pd.read_table('../P044/calls.tsv').merge(pd.read_table('../P062/results.tsv')[['gene','order']],validate='1:1')
 assert len(d)==64 and d.use.sum()==57
 print(d[~d.use].groupby(['partial','context']).size())
 d=d[d.use].copy()
 d['ranked']=d.context=='ranked'
 d['score']=[score(region(seq[g])) for g in d.gene]
 d['hit']=d.score>=304
 d.to_csv('results.tsv',index=False,sep='\t')
 for b,x in d.groupby('ranked'):
  print(b,len(x),x.hit.sum(),len(set(seq[g] for g in x.gene)),x[~x.flag].hit.agg(['sum','size']))
  r=x[x.order.str.len()>3].sort_values('gene').drop_duplicates('order')
  assert len(r)>=5
  null=mean(hit(''.join(rng.sample(s,len(s)))) for s in map(region,map(seq.get,r.gene)) for _ in range(1000))
  print('orders',len(r),r.hit.sum(),ci(int(r.hit.sum()),len(r)),null)
