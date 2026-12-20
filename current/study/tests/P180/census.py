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
  hits[p[0]].append(tuple(map(int,p[15:19])))
 return hits
i=pd.read_table('../P060/results.tsv').iloc[0].b
p=run([i],'pilot');print(i,p);assert len(p[i])==2
print(len(s),s.co.sum())
a=s[s.co&s.id.map(valid)&s.b.map(valid)].copy()
h=run(a.b.unique(),'all')
a['genus']=a.genome.map(t.str[5].str[3:])
a['cluster']=a.b.map(l.family)
a['n']=a.b.map(lambda i:len(h[i]))
a['length']=a.b.map(lambda i:len(str(raw[i].seq).rstrip('*')))
def group(x):
 d=h[x.b]
 if not d and 200<=x.length<=278:return 'short'
 if len(d)==2 and 400<=x.length<=550 and min(v-u+1 for u,v,_,_ in d)>=80 and d[0][3]<d[1][2]:return 'long'
 return 'other'
a['group']=a.apply(group,axis=1)
a.to_csv('pairs.tsv',sep='\t',index=False)
print(len(a),a.b.nunique(),a.genome.nunique(),a.cluster.nunique(),a.groupby('n').length.agg(['size','min','max']))
print(pd.crosstab(a.order,a.group))
for k in ['order','family','genus','cluster']:
 x=a[a.group=='short'][k];y=a[a.group=='long'][k]
 print(k,len(x),len(y),x.nunique(),y.nunique(),set(x)&set(y))
