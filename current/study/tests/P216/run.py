from Bio import Align,SeqIO
import Bio,random,sys,gzip,pandas as pd
print(sys.version,Bio.__version__,pd.__version__)
r=str(SeqIO.read('../../literature/P216/ref/pp.fa','fasta').seq)
a=Align.PairwiseAligner(mode='global',substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
sites=[709,751,752,794,839,869,870,908]
def score(s):
 x=a.align(r,s)[0].indices
 m={i+1:s[j] for i,j in x.T if i>=0 and j>=0}
 v=[i for i in m if 680<=i<=925]
 w=[i for i in v if i not in sites]
 return len(v)/246,sum(m[i]==r[i-1] for i in w)/max(1,len(w)),''.join(m.get(i,'-') for i in sites)
def shuffle(s,rng):
 return s[:-260]+''.join(rng.sample(s[-260:],260))
print(score(r),score(shuffle(r,random.Random(216))))
assert score(r)==(1,1,'CCCCCCCC') and score(shuffle(r,random.Random(216)))[2]!='CCCCCCCC'
if len(sys.argv)==1:exit()
p='FAD-oxidase_C,FAD_binding_4,Fer4_8'
d=pd.read_csv('../P215/calls.tsv',sep='\t')
d=d[d.pfam.isin([p,'CCG,'+p])].copy()
d['label']=d.pfam!=p
g=d[d.single & d.order.str.len().gt(3)].groupby('order').label.nunique()
orders=sorted(g[g==2].index)
assert len(orders)==8
seq={x.id:str(x.seq).rstrip('*') for x in SeqIO.parse(gzip.open('panel.gz','rt'),'fasta')}
print('catalogue',len(seq))
rng=random.Random(216)
for tag,z in [('train',d[d.single & d.order.isin(orders[::2])]),('hold',d[d.single & d.order.isin(orders[1::2])]),('adj',d[d.M])]:
 rows=[]
 for t in z.itertuples():
  s=seq.get(t.gene,'')
  if '*' in s or abs(len(s)-t.bp/3)>1:rows.append((0,0,'?',False))
  else:rows.append((*score(s),score(shuffle(s,rng))[2]=='CCCCCCCC'))
 z=z.copy()
 z[['cov','identity','pattern','null']]=rows
 z['ok']=(z['cov']>=.8)&(z.identity>=.25)
 z['retain']=z.ok & z.pattern.eq('CCCCCCCC')
 z.to_csv(tag,sep='\t',index=False)
 print(tag,z.groupby(['order','label'] if tag!='adj' else 'label').agg(n=('gene','size'),mapped=('ok','sum'),both=('retain','sum'),control=('null','sum')))
 if tag!='adj':
  f=z.groupby(['order','label'])[['ok','retain']].mean().unstack()
  eligible=(f.ok.min(axis=1)>=.8)&(f.retain[True]>=.8)
  passed=eligible&(f.retain[False]>=.8)&(f.retain[True]-f.retain[False]<=.15)
  print(eligible.sum(),passed.sum())
  if eligible.sum()<3 or passed.sum()<.75*eligible.sum() or z.null.mean()>.05:break
