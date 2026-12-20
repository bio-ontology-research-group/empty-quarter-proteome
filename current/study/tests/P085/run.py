import pandas as pd,random,gzip,subprocess,itertools
from Bio import SeqIO
from collections import defaultdict
random.seed(85)
p='../../../analysis/sorting_draft/'
rep=open('ids').read().strip()
t=pd.read_table(p+'inputs/taxonomy_r232.tsv').set_index('genome').canonical_gtdb_r232_classification.str.split(';').str[3]
d=pd.read_table(p+'results/shortlist/shortlist_loci_genes.tsv.gz',low_memory=False)
d=d[(d.focal_family==rep)&(d.offset==0)].set_index('gene')
d['order']=d.genome.map(t)
a=list(SeqIO.parse(gzip.open('members.gz','rt'),'fasta'))
assert a[0].id==rep and not a[0].seq
seq={r.id:str(r.seq) for r in a[1:]}
print(len(seq),len(d),d.genome.nunique(),d.order.isna().sum())
assert len(seq)==len(a)-1==len(d) and set(seq)==set(d.index) and d.genome.nunique()==173
d['complete']=['partial=00;' in r.description for r in sorted(a[1:],key=lambda r:d.index.get_loc(r.id))]
d['length']=d.index.map(lambda x:len(seq[x]))
d.to_csv('calls.tsv',sep='\t')
def scan(name,df):
 with open(name+'.fa','w') as f:
  for i in df.index:
   s=seq[i]
   for tag,v in [('F',s),('R',s[::-1]),('S',''.join(random.sample(s,len(s))))]:print('>'+tag+i,v,sep='\n',file=f)
 subprocess.run(['hmmsearch','--max','--cpu','1','--cut_ga','--domtblout',name+'.dom','models',name+'.fa'],stdout=open(name+'.log','w'),check=True)
 h=defaultdict(list)
 for l in open(name+'.dom'):
  if l.startswith('#'):continue
  x=l.split(); h[x[0],x[4][0]].append(tuple(map(int,x[15:19])))
 rows=[]
 for i in df.index:
  for tag in 'FRS':
   T,P=h[tag+i,'T'],h[tag+i,'P']
   spans=[(u,v) for a,b,u,v in P if b-a+1>=30]
   rows.append((i,tag,bool(T),any(b-a+1>=292 for a,b,u,v in T),bool(P),any(v<w or z<u for (u,v),(w,z) in itertools.combinations(spans,2))))
 return pd.DataFrame(rows,columns='gene tag t full p double'.split()).join(df[['genome','order','complete','length']],on='gene')
cols=['t','full','p','double']
o=d.loc[rep,'order']
print(o,scan('first',d.loc[[rep]]).to_string())
x=scan('discovery',d[d.order==o])
print(x.groupby('tag')[cols].sum())
x=pd.concat([x,scan('rest',d[d.order!=o])])
x.to_csv('results.tsv',index=False,sep='\t')
for y in [x,x[x.complete]]:
 print(y.groupby('tag')[cols].sum(),len(y)//3)
 f=y[y.tag=='F'].reset_index(drop=True)
 print(pd.crosstab(f.t,f.p),f.groupby('genome')[cols].any().sum())
 g=f.groupby(['order','genome'])[cols].all()
 print(len(g),g.sum(),g.groupby(level=0).agg({'full':['size','sum'],'double':'sum'}))
 print([g.drop(j,level=0).full.mean() for j in g.index.levels[0]])
