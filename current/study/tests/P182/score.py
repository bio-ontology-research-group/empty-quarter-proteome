import pandas as pd,subprocess,re,sys,Bio
from Bio import SeqIO
from scipy.stats import binomtest
print(sys.version,pd.__version__,Bio.__version__)
def read(p):
 return {r.id:str(r.seq) for r in SeqIO.parse(p,'fasta')}
def states(s):return re.sub('[a-z.]','',s)
def index(s):
 j=[i for i,x in enumerate(s) if x.isupper() or x=='-'][76]
 return sum(x.isalpha() for x in s[:j]) if s[j]!='-' else -1
p=read('pilot.afa')
assert index(p['2HY5_1'])==77 and states(p['2HY5_1'])[76]=='C' and states(p['2HY5_2'])[76]!='C'
assert {x.split()[0] for x in open('pilot.dom') if not x.startswith('#')}=={'pilot','2HY5_1','2HY5_2'}
print({i:states(s)[76] for i,s in p.items()})
l=pd.read_table('../P059/loci',keep_default_na=False).drop_duplicates('gene').set_index('gene')
t=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1].str.split(';').str[3]
h=set()
for line in open('pool.dom'):
 if line.startswith('#'):continue
 a=line.split()
 if a[10]=='1' and int(a[16])-int(a[15])+1>=.8*116 and int(a[18])-int(a[17])+1>=.65*int(a[2]):h.add(a[0])
seq={r.id:str(r.seq) for r in SeqIO.parse('pool.fa','fasta') if r.id in h}
def align(q,path):
 with open(path+'.fa','w') as f:
  for i,s in q.items():print('>'+i,s,sep='\n',file=f)
 with open(path+'.afa','w') as f:subprocess.run(['hmmalign','--outformat','afa','model.hmm',path+'.fa'],stdout=f,check=True)
 return read(path+'.afa')
a=align(seq,'hit')
k={i:index(s) for i,s in a.items() if index(s)>=0}
m=align({i:seq[i][:j]+'X'+seq[i][j+1:] for i,j in k.items()},'masked')
rows=[]
for i,j in k.items():
 g=i.split('::')[0];s=seq[i]
 if index(m[i])!=j or (i in l.index and l.loc[i,'offset']==0):continue
 rows.append([i,g,t[g],i in l.index,l.loc[i,'pfam'] if i in l.index else '.',len(s),j+1,s[j],int(s[j]=='C'),(s.count('C')-(s[j]=='C'))/(len(s)-1)])
d=pd.DataFrame(rows,columns='gene genome order near pfam length site aa C other'.split()).set_index('gene')
d.to_csv('sites.tsv',sep='\t')
print(len(h),len(k),len(d));print(d.groupby('pfam').agg({'genome':'nunique','order':'nunique','C':['size','sum']}))
print(d[d.near].groupby('order').C.agg(['size','sum']))
pairs=[]
for i,r in d[d.near].iterrows():
 b=d[(~d.near)&(d.genome==r.genome)&((d.length-r.length).abs()<=.2*r.length)&((d.other-r.other).abs()<=.02)]
 if b.empty:continue
 j=min(b.index,key=lambda x:(abs(b.loc[x,'length']-r.length),x))
 pairs.append([i,j,r.genome,r.order,r.C,b.loc[j,'C'],r.C-b.loc[j,'C']])
v=pd.DataFrame(pairs,columns='local distant genome order x y diff'.split())
v.to_csv('pairs.tsv',sep='\t',index=False)
u=v.groupby(['order','genome'])[['x','y','diff']].mean().groupby('order').mean()
print(len(v),v.genome.nunique(),len(u),u)
if len(u)>=6 and d.C.nunique()>1:
 z=u['diff'];print(z.mean())
 if (z!=0).any():
  b=binomtest(int((z>0).sum()),int((z!=0).sum()),alternative='greater');print(b,b.proportion_ci())
