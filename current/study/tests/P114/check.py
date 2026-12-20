import pandas as pd,gzip,subprocess
from Bio import SeqIO
from scipy.stats import binomtest
a=pd.read_csv('review/audit.tsv',sep='\t').set_index('next').sort_index()
b=pd.read_csv('rows.tsv',sep='\t').set_index('next').sort_index()
assert len(a)==58 and a.index.equals(b.index)
for x,y in [('order','order'),('focal','focal'),('gap','gap'),('hit','annotation'),('pfam','pfam')]:assert a[x].equals(b[y])
def tally(t):
 u=t.pivot(index=['order','genome'],columns='family',values='hit')
 return (u.M14-u.M30).groupby(level=0).mean().mean()
assert tally(a)==.875
wrong=a.copy();wrong.loc[wrong.hit.eq(1).idxmax(),'hit']=0
assert tally(wrong)!=.875
print('58 rows match, order mean',tally(a),'sign',binomtest(11,11).pvalue,'planted change detected')
with gzip.open('../P028/members.gz','rt') as h:
 records={r.id:r for r in SeqIO.parse(h,'fasta') if r.id in a.index and ' # ' in r.description}
with open('independent.fa','w') as f:
 for id in a.index:
  r=records[id];s=str(r.seq).rstrip('*')
  assert len(s)==b.loc[id,'length'] and ('partial=00' in r.description)==bool(b.loc[id,'complete'])
  print('>'+id,s,sep='\n',file=f)
subprocess.run(['hmmsearch','--cut_ga','--domtblout','independent.dom','../P028/model','independent.fa'],stdout=subprocess.DEVNULL,check=True)
d=pd.read_csv('independent.dom',header=None,comment='#',sep=r'\s+',usecols=[0,15,16])
a['hit']=(a.index.isin(d.loc[d[16]-d[15]>=69,0]) & a.strand.eq(a.adjacent_strand)).astype(int)
assert a.hit.equals(b.profile)
eligible=(b.complete.eq(1)&a.gap.ge(0)).groupby(a.genome).transform('all')
print(a[eligible].groupby('family').hit.agg(['sum','size']),tally(a[eligible]))
assert eligible.sum()==36 and a[eligible].hit.sum()==17 and tally(a[eligible])==.9
print('excluding serial locus',tally(a[eligible & ~a.genome.isin(a.loc[a.index.intersection(a.focal),'genome'])]))
with open('spwcounts.tex','w') as f:
 f.write(open('../P113/spwcounts.tex').read())
 for key,val in dict(next=b.annotation.sum(),diff=100*tally(a.assign(hit=b.annotation)),clean=eligible.sum()//2,hit=a[eligible].hit.sum()).items():
  print(r'\expandafter\def\csname Result@spw'+key+r'\endcsname{'+str(val)+'}',file=f)
