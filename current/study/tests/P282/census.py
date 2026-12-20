from ids import *
import pandas as pd,re,sys
def near(x,y):return 0<abs(x-y)<=4
assert near(1,5) and not near(1,6) and not near(1,1)
a=set(open('ids').read().split())
w=pd.read_table(p+'results/shortlist/shortlist_loci_genes.tsv.gz',low_memory=False)
w=w[w.genome.isin(a)&(w.focal_family==C)&(w.offset.abs()<=4)].copy()
o=pd.read_table(p+'inputs/taxonomy_r232.tsv').set_index('genome').canonical_gtdb_r232_classification.str.split(';').str[3]
w['order']=w.genome.map(o)
h={};ends={};f=set()
for l in gzip.open('members.gz','rt'):
 if not l.startswith('>'):continue
 g,_,s,_,e,_,strand,_,desc,fam=l[1:].split()
 c,i=g.rsplit('_',1)
 ends[c]=max(ends.get(c,0),int(i))
 if fam=='family='+C:f.add(g)
 assert fam!='family='+D
 h[g]=(int(s),int(e),'+' if strand=='1' else '-',desc.split(';')[1][8:])
assert f==set(w[w.offset==0].gene) and set(w.genome)==a
for r in w.itertuples(index=False):
 assert h[r.gene][:3]==(r.start,r.end,r.strand)
 assert near(r.index,r.focal_index)==(r.offset!=0)
w['partial']=[h[g][-1] for g in w.gene]
w['terminal']=[int(i) in (1,ends[c]) for c,i in (g.rsplit('_',1) for g in w.gene)]
w.to_csv('windows.tsv',sep='\t',index=False)
n=w[w.offset!=0].drop_duplicates('gene')
q=n[(n.partial!='00')&n.terminal]
b=set(w.groupby('genome').filter(lambda x:len(x)!=9*(x.offset==0).sum()).genome)
print(sys.version,pd.__version__,len(a),len(f),len(n),n.partial.value_counts(),len(q),q.genome.nunique(),q.order.value_counts(),len(b),len(b|set(q.genome)))
