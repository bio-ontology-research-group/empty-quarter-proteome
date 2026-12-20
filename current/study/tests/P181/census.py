import pandas as pd,sys,gzip,Bio,subprocess,collections
from Bio import SeqIO
print(sys.version,pd.__version__,Bio.__version__)
s=pd.read_table('../P179/screen.tsv',keep_default_na=False)
l=pd.read_table('../P059/loci',keep_default_na=False).drop_duplicates('gene').set_index('gene')
t=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1].str.split(';')
raw=SeqIO.to_dict(SeqIO.parse(gzip.open('../P178/members.gz','rt'),'fasta'))
def valid(i):
 r=l.loc[i];p=raw[i].description.split()
 assert (int(p[2]),int(p[4]),int(p[6]))==(r.start,r.end,1 if r.strand=='+' else -1)
 return 'partial=00' in raw[i].description and not set(str(raw[i].seq).rstrip('*'))-set('ACDEFGHIKLMNPQRSTVWY')
def run(ids,name):
 with open(name+'.fa','w') as f:
  for i in ids:
   q=str(raw[i].seq).rstrip('*')
   print('>'+i,q,'>rev'+i,q[::-1],sep='\n',file=f)
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',name+'.dom','../P059/rh.hmm',name+'.fa'],stdout=subprocess.DEVNULL,check=True)
 hits=collections.defaultdict(list)
 for row in open(name+'.dom'):
  if row.startswith('#'):continue
  p=row.split();assert not p[0].startswith('rev')
  hits[p[0]].append(tuple(map(int,p[15:21])))
 return hits
i=pd.read_table('../P060/results.tsv').iloc[0].b
p=run([i],'pilot');print(i,p);assert len(p[i])==2
a=pd.read_table('../P180/pairs.tsv',keep_default_na=False).query("group=='short'").copy()
w=pd.read_table('../P059/loci',keep_default_na=False)
k=['genome','contig','focal_index']
f=w.merge(w[w.offset==0][k+['gene','strand']].rename(columns={'gene':'id','strand':'orientation'}),on=k,validate='m:1').merge(a[['id','b']],on='id',validate='m:1')
assert (f['index']==f.focal_index+f.offset).all() and f.offset.abs().max()==5 and not f.duplicated(['id','offset']).any()
assert (f.gene==f.b).sum()==len(a)==93
f=f[(f.gene!=f.id)&(f.gene!=f.b)].copy()
f['valid']=f.gene.map(valid)
f['length']=f.gene.map(lambda i:len(str(raw[i].seq).rstrip('*')))
a['seen']=a.id.map(f.id.value_counts()).fillna(0)
a['intact']=a.id.map(f[f.valid].id.value_counts()).fillna(0)
print(len(a),a.genome.nunique(),len(f),f.gene.nunique(),f.valid.sum(),pd.crosstab(a.order,a.intact))
print(a.seen.value_counts(),a.query('intact==9').order.nunique())
h=run(f.gene.unique(),'all')
f['hits']=f.gene.map(lambda i:h[i])
def compact(r):
 if not r.valid or len(r.hits)!=1 or not 80<=r.length<=160:return False
 u,v,_,_,x,y=r.hits[0]
 split=r.offset==(-2 if r.orientation=='+' else 2) and r.strand==r.orientation
 return not split and v-u+1>=70 and y-x+1>=.7*r.length and r.pfam in ('-','Rhodanese','')
f['compact']=f.apply(compact,axis=1)
for k,v in [('any',f.hits.map(bool)),('compact',f.compact)]:
 a[k]=a.id.isin(f[v].id)
 print(k,a[k].sum(),a.query('intact==9')[k].sum(),a[a[k]].order.value_counts())
print(f[f.hits.map(bool)].groupby(['pfam','compact']).length.agg(['size','min','max']))
for name,t in [('flanks',f),('windows',a)]:t.to_csv(name+'.tsv',sep='\t',index=False)
