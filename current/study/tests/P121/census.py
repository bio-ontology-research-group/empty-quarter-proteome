import re, gzip, numpy as np,pandas as pd,sys
from Bio.SeqUtils.ProtParamData import kd
from Bio.SeqIO.FastaIO import SimpleFastaParser as fasta
from collections import Counter
from statistics import NormalDist
from pathlib import Path
ref=next(fasta(open('../../literature/P121/archived.fa')))[1]
target='49Dr2__self_SemiBin_447_sub::49Dr2_360159_21'
def scores(s):
 a=[m.start() for m in re.finditer('(?=M..HH)',s)]
 b=[m.start() for m in re.finditer('(?=M..M..MH..MM)',s)]
 w=s[a[0]-42:a[0]-5] if len(a)==1 and a[0]>=42 else ''
 peak=max((sum(kd[x] for x in w[i:i+19])/19 for i in range(19)),default=-10) if w and set(w)<=kd.keys() else -10
 return len(a),len(b),w,peak,not b and peak>=1.6
rep=next(s for h,s in fasta(open('../P008/eq.fa')) if h==target)
for s in (ref,ref[::-1],rep,rep.replace('MIPHH','MIPAA')):print(scores(s))
assert scores(ref)[:2]==(1,1) and scores(ref[::-1])[:2]==(0,0) and not scores(rep.replace('MIPHH','MIPAA'))[-1]
if len(sys.argv)>1:sys.exit()
base=Path('../../../analysis')
tax=pd.read_table(base/'sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1]
bad=set(open(base/'revision/flags/mag_exclusion_union.txt').read().split())
rng=np.random.default_rng(121)
rows=[]
for h,s in fasta(gzip.open('../P008/members.gz','rt')):
 if ' ' not in h: family=h;continue
 if family!=target:continue
 k=h.split()[0];g=k.split('::')[0];order=tax[g].split(';')[3]
 s=s.removesuffix('*')
 ok='partial=00' in h and set(s)<=kd.keys()
 a,b,w,v,y=scores(s)
 p=0
 if ok and w and not b:
  z=rng.permuted(np.tile([round(kd[x]*10) for x in w],(1000,1)),axis=1)
  p=(np.lib.stride_tricks.sliding_window_view(z,19,axis=1).sum(axis=2).max(axis=1)>=304).mean()
 rows.append([k,g,order,g in bad,ok,len(s),a,b,w,v,y,p])
d=pd.DataFrame(rows,columns='key genome order flag ok length first second window peak hit expected'.split())
assert len(d)==d.key.nunique()==285
d.to_csv('results.tsv',index=False,sep='\t')
o=d[(~d.genome.duplicated(False))&d.ok&~d.flag&(d.order!=tax[target.split('::')[0]].split(';')[3])].sort_values('genome').drop_duplicates('order')
o.to_csv('orders.tsv',index=False,sep='\t')
for t in [d[~d.ok],d[d.ok],o]:
 print(len(t),Counter(t['first']),Counter(t.second),sum(t.hit),t.hit.mean(),t.expected.mean(),sum(t.window!=''),sum(t.peak>=1.6))
n=len(o);p=o.hit.mean();z=NormalDist().inv_cdf(.975)
print('Wilson',[(p+z*z/(2*n)+i*z*np.sqrt(p*(1-p)/n+z*z/(4*n*n)))/(1+z*z/n) for i in [-1,1]])
