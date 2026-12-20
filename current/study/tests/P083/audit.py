import pandas as pd, Bio, gzip,subprocess,sys
from Bio import SeqIO
print(sys.version,pd.__version__,Bio.__version__)
def scan(tag,S):
 with open(tag+'.fa','w') as f:
  for i,s in S.items():
   for a,b in [(i,s),('rev'+i,s[::-1])]: print('>'+a,b,sep='\n',file=f)
 subprocess.run(['hmmsearch','--max','--cut_ga','--domtblout',tag+'.tbl','models',tag+'.fa'],stdout=open(tag+'.log','w'),check=True)
 h={i:[] for i in S}
 for l in open(tag+'.tbl'):
  if l.startswith('#'):continue
  t=l.split()
  assert not t[0].startswith('rev')
  h[t[0]].append((t[3][-1],(int(t[16])-int(t[15])+1)/int(t[5]),int(t[17]),int(t[18])))
 return h
s=str(SeqIO.read('ref.fa','fasta').seq)
assert len(s)==324
a,b=sorted(scan('pilot',{'ref':s})['ref'],key=lambda x:x[2])
print(a,b)
assert a[0]+b[0]=='NC' and a[3]<b[2] and min(a[1],b[1])>=.5
if len(sys.argv)>1:quit()
d=pd.read_table('pairs')
q=set(d.gene_n)|set(d.gene_c)
r={}
for x in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
 if x.id in q and len(x.seq):
  assert x.id not in r
  r[x.id]=x
assert set(r)==q
S={}
for k in 'nc':
 good=[]
 for _,x in d.iterrows():
  i=x['gene_'+k]; y=r[i];s=str(y.seq).removesuffix('*')
  lo,hi,st=map(int,y.description.split(' # ')[1:4])
  assert (lo,hi,st)==(x['start_'+k],x['end_'+k],1 if x.strand=='+' else -1)
  good.append('partial=00' in y.description and set(s)<=set('ACDEFGHIKLMNPQRSTVWY'))
  if good[-1]:assert hi-lo+1==3*(len(s)+1)
  S[i]=s
 d['ok'+k]=good
 d['len'+k]=d['gene_'+k].map(lambda i:len(S[i]))
e=d[d.okn&d.okc].copy()
m=e.groupby('family_n').genome.nunique()
main=m[m>=10].index
assert len(main)>=2 and e[e.family_n.isin(main)].order.nunique()>=2
print(len(d),len(e),m)
i,j=e.iloc[0][['gene_n','gene_c']]
print(scan('first',{i:S[i],j:S[j]}))
h=scan('allseq',{i:S[i] for i in sorted(set(e.gene_n)|set(e.gene_c))})
for k in 'nc':
 e[k]=e['gene_'+k].map(lambda i: {a[0] for a in h[i]}=={k.upper()} and max(a[1] for a in h[i])>=.5)
e['both']=e.n&e.c
e['longer']=e.lenn>e.lenc
d.join(e[['n','c','both','longer']]).to_csv('results.tsv',index=False,sep='\t')
print(e.groupby('order').both.agg(['size','sum']))
print(e.groupby('family_n')[['n','c','both','longer']].sum().to_string())
print('genomes',d.genome.nunique(),e.genome.nunique(),e.groupby('genome').both.all().sum())
for f,g in e.groupby('family_n'):
 u=g.groupby(['genome','order'])[['both','longer']].all().reset_index()
 a=[u[u.order!=o].both.mean() for o in u.order.unique()]
 print(f,len(u),u.order.nunique(),u.both.sum(),u.longer.sum(),min(a),max(a),'all',d[d.family_n==f].genome.nunique(),g.lenn.min(),g.lenn.max(),g.lenc.min(),g.lenc.max())
