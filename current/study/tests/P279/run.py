import pandas as pd,sys
from scipy.stats import binomtest
print(sys.version,pd.__version__)
p='../analysis/sorting_draft/'
a='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
b='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
def pos(offset,strand):return offset*(1 if strand=='+' else -1)
assert pos(2,'-')==pos(-2,'+')==-2 and pos(-2,'-')!=-2
w=pd.read_table(p+'results/shortlist/shortlist_loci_genes.tsv.gz',low_memory=False)
def loci(f):return w[(w.focal_family==f)&(w.offset==0)].genome.value_counts()
t=pd.read_table(p+'inputs/taxonomy_r232.tsv').set_index('genome').canonical_gtdb_r232_classification.str.split(';').str[3]
s=w[(w.focal_family==b)&(w.genome.map(loci(b))==1)].copy()
s['pos']=[pos(i,j) for i,j in zip(s.offset,s.genome.map(s[s.offset==0].set_index('genome').strand))]
s['order']=s.genome.map(t)
s['length']=s.end-s.start+1
x=s.pivot(index='genome',columns='pos',values='family')
z=x[(x[-3]==a)&(x.index.map(loci(a))==1)]
assert len(z)==16
m='o__Mycobacteriales'
d=z[z.index.map(t)==m]
assert len(d)==8
def detail(q):
 return s[s.genome.isin(q.index)&s.pos.between(-3,0)].sort_values(['genome','pos'])[['genome','order','pos','strand','family','gene','length','pfam','product']]
print(detail(d.head(1)).to_string(index=False))
v=d[-2].dropna()
v=v[~v.isin(['-',a,b])].value_counts()
print(v)
detail(d).to_csv('tests/P279/discovery.tsv',sep='\t',index=False)
if v.empty or v.iloc[0]<6:sys.exit('Discovery failed')
f=v.index[0]
h=z.drop(d.index)
detail(h).to_csv('tests/P279/evaluation.tsv',sep='\t',index=False)
def rate(q,i):
 r=q[i].eq(f).groupby(q.index.map(t)).mean()
 print(i,r,r.mean())
 return r
r=rate(h,-2)
print(binomtest(int((r>.5).sum()),len(r)).proportion_ci(),[r.drop(i).mean() for i in r.index])
if r.min()<=.5:sys.exit('Recurrence failed')
