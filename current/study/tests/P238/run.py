from Bio import SeqIO
import pandas as pd,subprocess,gzip
open('model','wb').write(gzip.open('../../literature/P236/PF02036.gz').read())
def scan(n,d):
 with open(n+'.fa','w') as f:
  for k,v in d.items():print('>'+k,v,sep='\n',file=f)
 with open(n+'.log','w') as f:subprocess.run(['hmmsearch','--cpu','1','--max','--cut_ga','--domtblout',n+'.dom','model',n+'.fa'],stdout=f,check=True)
 return [l.split() for l in open(n+'.dom') if not l.startswith('#')]
s=SeqIO.read('../../literature/P236/P22307.fasta','fasta').seq
p=scan('pilot',{'P22307':s,'reverse':s[::-1]})
assert len(p)==1 and p[0][0]=='P22307' and int(p[0][16])-int(p[0][15])+1>=71
print(p[0][17:19])
x=pd.read_table('../P237/results.tsv',index_col=0)
ends={t[0]:int(t[18]) for l in open('../P237/all.dom') if not l.startswith('#') for t in [l.split()] if int(t[16])-int(t[15])+1>=64}
x=x[x.held&x.index.isin(ends)]
assert len(x)==24 and x.ok.all()
r=SeqIO.to_dict(SeqIO.parse('../P237/all.fa','fasta'))
m=scan('test',{i:r[i].seq for i in x.index})
x['match']=x.index.isin([t[0] for t in m if int(t[17])>ends[t[0]] and int(t[16])-int(t[15])+1>=71])
print(len(m),x.groupby(['original','pfam']).match.agg(['size','sum']))
z=x[~x.original&(x.pfam=='HxlR,SCP2')]
for k in ['family','order']:
 print(k,z[k].nunique(),[z[z[k]!=v].match.mean() for v in z[k].unique()])
x.to_csv('check.tsv',sep='\t')
