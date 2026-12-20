import gzip,csv,collections as c
from fractions import Fraction as F
import numpy as np
rows=[l.rstrip().split('\t') for l in gzip.open('../P058/window.gz','rt')]
bygene={r[6]:r for r in rows}
assert len(rows)==len(bygene)
genomes={r['g']:r['order'] for r in csv.DictReader(open('../P058/genomes.csv'))}
size=c.Counter(genomes.values())
carrier=c.Counter()
data=[]
for id,r in bygene.items():
 if r[0] not in genomes or r[11]!='COG0659' or r[14]!='STAS,Sulfate_transp':continue
 a,i=id.rsplit('_',1)
 if not all(a+'_'+str(int(i)+o) in bygene for o in range(-2,3)):continue
 f=1 if r[7]=='V45PRr1__self_SemiBin_488::V45PRr1_161295_16' else -1
 carrier[r[0],f]+=1
 p=bygene[a+'_'+str(int(i)+int(r[5]+'1'))]
 if p[5]==r[5] and p[14]=='Usp':
  assert p[11]=='COG0589'
  data.append((r[0],f,p[7]))
w=c.defaultdict(F)
for g,f,k in data:w[k]+=F(f,39*size[genomes[g]]*carrier[g,f])
z=np.loadtxt('orders.tsv').mean(0)
assert np.allclose(z,[float(w[k]) for k in sorted(w)])
assert len(data)==88 and len(w)==18
print('top by count,weighted,overall',c.Counter(k for g,f,k in data if f>0).most_common(1),float(max(w.values())),float(sum(w.values())))
print('maximum share',float(max(w.values())/sum(w.values())))
