import re,sys,gzip
from pathlib import Path
import numpy as np,pandas as pd
from Bio.SeqUtils.ProtParamData import kd
from Bio.SeqIO.FastaIO import SimpleFastaParser as fasta
lit=Path('../../literature/P122')
def encode(s):return np.array([round(kd[c]*10) for c in s])
def windows(x):
 c=np.cumsum(np.pad(x,((0,0),(1,0))),axis=1)
 return c[:,19:]-c[:,:-19]
def hit(x):
 if x.shape[1]<41:return np.zeros(len(x),bool)
 a=windows(x)>=304
 return (a.shape[1]-1-a.argmax(1)-a[:,::-1].argmax(1)>=22)&a.any(1)
def test(s):return hit(encode(s)[None,:])[0]
def anchors(s):return [m.start() for m in re.finditer('(?=M..HH)',s)]
def pilot():
 s='I'*19+'DDD'+'L'*19
 assert test(s) and not test(s[:22]+'D'*19) and not test(s[1:])
 r=next(fasta(open(lit.parent/'P121/archived.fa')))[1]
 for q in (r,r[17:]):
  assert not test(q[35:anchors(q)[0]])
 print('planted pair, disrupted, too short, two reference starts passed')
def calibration():
 bad=set((lit/'blacklist').read_text().split())
 rows=[]
 for f in ['alpha','signalp']:
  it=iter((lit/(f+'.fasta')).read_text().splitlines())
  for k,s,t in zip(it,it,it):
   if k in bad or len(s)<100 or set(s)-kd.keys():continue
   assert len(s)==len(t)
   n=sum(45<=(m.start()+1+m.end())/2<=91 for m in re.finditer('H+|h+',t))
   if f=='signalp':
    if '|SP|' not in k:continue
    group='SP'
   elif n:group='multi' if n>=2 else 'one'
   else:continue
   rows.append((k,group,test(s[35:100])))
 d=pd.DataFrame(rows,columns=['key','group','hit'])
 d.to_csv('calibration.tsv',sep='\t',index=False)
 g=d.groupby('group').hit.agg(['sum','size','mean'])
 print(g)
 assert g['size'].min()>=20 and g.loc['multi','mean']>=.30 and g.loc[['SP','one'],'mean'].max()<=.10
if __name__=='__main__':pilot();calibration()
