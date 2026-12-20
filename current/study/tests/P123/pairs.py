from pilot import sites,kd
from pathlib import Path
from Bio.SeqIO.FastaIO import SimpleFastaParser
import pandas as pd,numpy as np,sys
base=Path('../../../analysis')
p=base/'literature/novelty/parallel'
challenge=len(sys.argv)>1
if challenge:
 z=pd.read_table(p/'check10.tsv')
 a=z[z['copy']==1].set_index('cyt');b=z[z['copy']==2].set_index('cyt')
 assert a.index.equals(b.index)
 d=pd.DataFrame(dict(center=a.gene,downID=b.gene,tax=a.tax,other=b.family,genome=a.mag))
else:d=pd.read_table(p/'pairs.tsv')
f=p/'holdout.faa' if challenge else base/'revision/order/raw/local.faa'
seq={h.split()[0]:s.removesuffix('*') for h,s in SimpleFastaParser(open(f))}
bad=set((base/'revision/flags/mag_exclusion_union.txt').read_text().split())
rng=np.random.default_rng(123)
def shuffle(s):
 a=np.tile(np.array(list(s[:40])),(1000,1))
 j=(a[0]!='C');j[0]=False
 a[:,j]=rng.permuted(a[:,j],axis=1)
 return np.mean([bool(sites(''.join(i))) for i in a])
for col,t in [('center','u'),('downID','v')]:
 ss=[seq[i] for i in d[col]]
 d[t+'ok']=[s.startswith('M') and len(s)>=40 and not set(s)-kd.keys() for s in ss]
 d[t+'C']=['C' in s[:40] for s in ss]
 d[t+'pos']=[','.join(map(str,sites(s))) for s in ss]
 d[t]=d[t+'pos']!=''
 if t=='v':d['null']=[shuffle(s) for s in ss]
d['eligible']=d.uok&d.vok
d['only']=d.v&~d.u
d['reverse']=d.u&~d.v
d['clean']=~d.genome.isin(bad)
e=d[d.eligible]
o=e[e.clean].sort_values('center').drop_duplicates('tax')
d['panel']=d.index.isin(o.index)
d.to_csv(('challenge' if challenge else 'local')+'.tsv',sep='\t',index=False)
for r in [e,o]:
 print(len(r),r[['uC','vC','u','v','only','reverse']].sum().to_dict(),r.null.mean(),r.tax.nunique(),r.other.nunique())
print(e.groupby('other')['only'].agg(['sum','size']).to_string())
if challenge:assert len(e)>=8 and e['only'].mean()>=.5 and not e.reverse.any()
else:
 print(e.groupby('pair')['only'].agg(['sum','size']))
 assert len(e)>=40 and len(o)>=12 and o['only'].mean()>=.5 and o['only'].mean()-o.reverse.mean()>=.4 and o.v.mean()-o.null.mean()>=.25
