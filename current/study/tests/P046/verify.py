import pandas as pd,ast,gzip
from Bio import SeqIO
from collections import Counter
d=pd.concat(pd.read_table(str(n)+'.tsv',keep_default_na=False,sep='\t') for n in (0,1,-1)).set_index('gene')
q={r.id:str(r.seq) for r in SeqIO.parse(gzip.open('members.gz','rt'),'fasta') if 'partial=00' in r.description and str(r.seq).isalpha() and not set(r.seq).difference('ACDEFGHIKLMNPQRSTVWY')}
m={r.id:str(r.seq).upper() for r in SeqIO.parse('all.aln','fasta')}
def cols(n,*sites):return [[j for j,c in enumerate(m[n]) if c!='-'][x-1] for x in sites]
i,j=cols('GilR',65,125)
print(i,j,cols('AknOx',70,130),cols('At28',111,174))
assert set(d.index)=={l.split()[1] for l in open('ids')} and len(d)==996
assert set(q)==set(d[d.pair!='?'].index)==set(m)-{'GilR','AknOx','At28'}
a=[]
for k,s in q.items():
 u,v=ast.literal_eval(d.loc[k,'maps'])
 ok=u[2:4]==v[2:4] and all(min(x[2:4])>=0 and min(x[4:])>=4 and x[0]>=150 and x[1]>=250 for x in [u,v])
 x,y=u[2:4]
 p=s[x]+s[y] if ok else '-'
 assert p==d.loc[k,'pair']
 t=m[k];assert t.replace('-','')==s
 a.append([k,p,t[i]+t[j],ok and all(t[c]!='-' and len(t[:c].replace('-',''))==z for c,z in [(i,x),(j,y)])])
df=pd.DataFrame(a,columns=['gene','p','msa','same']).set_index('gene').join(d)
df.to_csv('check.tsv',sep='\t')
print(len(df),df.msa.value_counts().head(12),sum(df.msa.str.endswith('C')))
for f in [df,df[df.copies==1],df[~df.flag]]:
 r=f[f.p!='-']
 print(len(f),len(r),r.genome.nunique(),r.order.nunique(),Counter(r.p),sum(r.same),Counter(r.msa))
print(df.loc[df.index.str.contains('980504_63')].T)
