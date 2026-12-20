from pathlib import Path
import numpy as np,pandas as pd,sys,re
from Bio.SeqUtils.ProtParamData import kd
from Bio.SeqIO.FastaIO import SimpleFastaParser
from statistics import NormalDist
def peaks(x):
 c=np.cumsum(np.pad(x,((0,0),(1,0))),axis=1)
 return (c[:,19:]-c[:,:-19]).max(axis=1)
def enc(s):return np.array([round(kd[a]*10) for a in s])
def peak(s):return peaks(enc(s)[None,:])[0]
assert peak('I'*19)==855 and peak('I'*9+'D'*10)<304
print('pilot passed')
lit=Path('../../literature/P122')
bad=set((lit/'blacklist').read_text().split())
def summary(df):
 n=len(df); k=int(df.hit.sum());p=k/n;z=NormalDist().inv_cdf(.975);v=z*z/n
 print(k,n,p,(p+v/2+np.array([-1,1])*z*np.sqrt((p*(1-p)+v/4)/n))/(1+v))
 return p
for f in ['alpha','signalp']:
 it=iter((lit/(f+'.fasta')).read_text().splitlines())
 rows=[]
 for k,s,t in zip(it,it,it):
  if k in bad or not 60<=len(s)<=130 or set(s)-kd.keys(): continue
  assert len(s)==len(t)
  if f=='alpha':
   if len(re.findall('H+|h+',t))!=1:continue
  elif '|NO_SP|' not in k:continue
  rows.append([k,len(s),peak(s),peak(s)>=304])
 d=pd.DataFrame(rows,columns=['id','length','peak190','hit'])
 d.to_csv(f+'.tsv',sep='\t',index=False)
 print(f); p=summary(d)
 assert len(d)>=20 and (p>=.4 if f=='alpha' else p<=.15)
if len(sys.argv)>1:sys.exit()
tax=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1]
calls=pd.read_table('../P019/calls.tsv',dtype=str).set_index('gene')
rows=[]
for h,s in SimpleFastaParser(open('../P019/raw.fa')):
 k=h.split()[0];s=s.removesuffix('*')
 assert ('partial=00' in h)==(calls.loc[k,'partial']=='00')
 if 'partial=00' not in h:continue
 assert not set(s)-kd.keys()
 rows.append([k,tax[k.split('::')[0]].split(';')[3],s,peak(s),peak(s)>=304])
d=pd.DataFrame(rows,columns=['gene','order','seq','peak190','hit']).sort_values('gene')
d.to_csv('calls.tsv',sep='\t',index=False)
print('total',len(calls),'complete');summary(d);print('distinct');summary(d.drop_duplicates('seq'))
o=d[d.order!='o__'].drop_duplicates('order').copy()
assert len(o)>=12
print('order');summary(o)
rng=np.random.default_rng(154)
o['expected']=[(peaks(rng.permuted(np.tile(enc(s),(1000,1)),axis=1))>=304).mean() for s in o.seq]
o.to_csv('orders.tsv',sep='\t',index=False)
print('expected',o.expected.mean(),'max',d.peak190.max()/190)
