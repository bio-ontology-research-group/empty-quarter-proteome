import gzip,platform,subprocess
import pandas as pd,Bio
from Bio import SeqIO
print(platform.python_version(),pd.__version__,Bio.__version__)
a=pd.read_table('../P235/counts.tsv').set_index('genome')
x=pd.read_table('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz',keep_default_na=False)
g=pd.read_table('ids',header=None)[1]
x=x[x.focal_family=='58Sr1__single_SemiBin_123::58Sr1_980504_63'].set_index('gene').loc[g]
assert x.index.is_unique
r=SeqIO.to_dict(SeqIO.parse(gzip.open('members.gz','rt'),'fasta'))
assert set(g)==set(r)
x['held']=x.genome.map(a.held)
x['order']=x.genome.map(a.order)
x['ok']=['partial=00' in r[i].description and set(r[i].seq)<=set('ACDEFGHIKLMNPQRSTVWY') for i in g]
x['len']=[len(r[i]) for i in g]
assert ((x.end-x.start+1==3*(x.len+1))|~x.ok).all()
def scan(name,seq):
 with open(name+'.fa','w') as f:
  for i,t in seq.items():print('>'+i,t,sep='\n',file=f)
 with open(name+'.log','w') as f:subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',name+'.dom','profile',name+'.fa'],stdout=f,check=True)
 return {t[0]:int(t[18]) for line in open(name+'.dom') if not line.startswith('#') for t in [line.split()] if int(t[17])<=30 and (int(t[16])-int(t[15])+1)>=.7*int(t[5])}
old=pd.read_table('../P236/labels.tsv',header=None)
i=old.iloc[0,0]
assert set(scan('pilot',{i:r[i].seq,'reverse':r[i].seq[::-1]}))=={i}
hit=scan('all',{i:r[i].seq for i in g if x.at[i,'ok']})
x['tail']=x.len-x.index.map(hit)
x['original']=x.family==open('../P236/families').read().strip()
x[['genome','order','held','family','original','ok','pfam','len','tail']].to_csv('results.tsv',sep='\t')
print(x.groupby(['held','original','ok'])['tail'].agg(['size','count','min','max']))
print(x.loc[~x.original&x['tail'].notna(),['held','order','pfam','tail']].to_string())
raw={t[0] for line in open('all.dom') if not line.startswith('#') for t in [line.split()] if int(t[16])-int(t[15])+1>=.7*int(t[5])}
assert set(old[0])<=raw
print("old failed start",sorted(set(old[0])-hit.keys()))
z=x[x.held&~x.original&x['tail'].notna()]
print(len(z),z.family.nunique(),z.order.nunique(),len(set(z.order)-set(old[1])))
print(z[~z.order.isin(old[1])].groupby('pfam')[['family','order']].nunique())
