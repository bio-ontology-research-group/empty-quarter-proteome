import pandas as pd, subprocess, gzip
from Bio import SeqIO
p='../../P254/'
a=pd.read_table(p+'rows.tsv')
b=pd.read_table(p+'controls.tsv',names=a.columns)
a=a[a.status=='test'].copy()
b=b[b.status=='test'].copy()
for f in [a,b]:
 f['bin']=f.gene.str.split('::').str[0]
 f['same']=f.strand.astype(int)==f.orientation.astype(int)
b.order=b.bin.map(a.set_index('bin').order)
S={r.id:r for r in SeqIO.parse(gzip.open('../members.gz','rt'),'fasta') if len(r)}
assert set(S)==set(a.gene)|set(a.upstream)|set(b.gene)|set(b.upstream)
print(len(S))
def valid(x):
 return 'partial=00;' in S[x].description and set(str(S[x].seq))<=set('ACDEFGHIKLMNPQRSTVWY')
def strand(x):
 return int(S[x].description.split('#')[3])
def hits(model,ids,rev=False):
 with open('review.fa','w') as w:
  for i in sorted(ids):
   print('>'+i,S[i].seq[::-1] if rev else S[i].seq,sep='\n',file=w)
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--tblout','calls',model,'review.fa'],stdout=subprocess.DEVNULL,check=True)
 return {l.split()[0] for l in open('calls') if not l.startswith('#')}
v='../../P257/PF07884'
u=set(a.upstream)|set(b.upstream)
V=hits(v,u)
print('reverse VKOR',hits(v,u,True))
P=hits('../../P028/model',set(a.gene)|set(b.gene))
for f in [a,b]:
 assert f.gene.map(strand).eq(f.strand.astype(int)).all() and f.upstream.map(strand).eq(f.orientation.astype(int)).all()
 for r in f.itertuples():
  chrom,num=r.gene.rsplit('_',1)
  assert r.upstream==chrom+'_'+str(int(num)-int(r.strand))
 f['complete']=f.gene.map(valid)&f.upstream.map(valid)
 f['index']=f.gene.map(valid)&f.gene.isin(P)
 f['v']=f.upstream.isin(V)
 f['yes']=f.complete&f.same&f.v&f['index']
 f['worst']=f.yes|(~f.complete & f.same)
 f['len']=f.gene.map(lambda i:len(S[i]))
 f['frac']=f.gene.map(lambda i:sum(c in 'AILMFWVY' for c in S[i].seq)/len(S[i]))
 print(f.groupby(['complete','index','v','same','yes','hit']).size())
 print(f[f.yes].family.value_counts())
for f in [a,a[a.family!=a.family.mode()[0]]]:
 x=f.groupby('order').yes.mean()
 y=[x.drop(i).mean() for i in x.index]
 print(len(f),f.yes.sum(),len(x),(x>0).sum(),x.mean(),min(y),max(y))
c=b.merge(a,on=['bin','order'],suffixes=('_b','_a'))
for f in [c,c[c.index_a & c.index_b & (c.len_a/c.len_b).between(.8,1.25) & ((c.frac_a-c.frac_b).abs()<=.1)]]:
 h=f.groupby(['order','bin'])[['yes_a','yes_b','worst_b']].mean()
 print(len(f),len(h),h.yes_a.sum(),f.yes_b.sum(),len(h.groupby(level=0)),h.groupby(level=0).mean().mean())
print(a[~a.yes][['family','order','complete','hit']])
print(c.loc[c.index_a & c.index_b & (c.len_a/c.len_b).between(.8,1.25) & ((c.frac_a-c.frac_b).abs()<=.1),['complete_a','complete_b']].value_counts())
print('overlap',u&(set(a.gene)|set(b.gene)))
q=c[c.index_a & c.index_b & (c.len_a/c.len_b).between(.8,1.25) & ((c.frac_a-c.frac_b).abs()<=.1)&c.complete_a&c.complete_b]
h=q.groupby(['order','bin'])[['yes_a','yes_b']].mean()
print('strict',len(q),len(h),h.yes_a.sum(),len(h.groupby(level=0)),h.groupby(level=0).mean().mean())
