from Bio import SeqIO
from collections import defaultdict
import pandas as pd,numpy as np,gzip,sys,subprocess
lines=open('../P059/rh.hmm').readlines()
j=28+3*68
t=lines[j].split()
assert t[0]=='69'
lines[j]=' '.join([t[0]]+lines[25].split()[1:]+t[21:])+'\n'
open('mask.hmm','w').writelines(lines)
def score(seq,p):
 fn=p+'.fa'
 with open(fn,'w') as f:
  for i,s in seq.items():print('>'+i,s,'>rev'+i,s[::-1],sep='\n',file=f)
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',p+'.dom','../P059/rh.hmm',fn],stdout=subprocess.DEVNULL,check=True)
 hits=defaultdict(list)
 for l in open(p+'.dom'):
  if l.startswith('#'):continue
  t=l.split();hits[t[0]].append(int(t[16])-int(t[15])+1)
 print('reversed hits',sum(i.startswith('rev') for i in hits))
 maps=[]
 for model in ["../P059/rh",'mask']:
  path=p+model.split("/")[-1]+'.sto'
  with open(path,'w') as f:subprocess.run(['hmmalign',model+'.hmm',fn],stdout=f,check=True)
  rf='';al=defaultdict(str);pp=defaultdict(str)
  for line in open(path):
   t=line.split()
   if line.startswith('#=GC RF '):rf+=t[-1]
   elif line.startswith('#=GR'):pp[t[1]]+=t[-1]
   elif len(t)==2 and not line.startswith('#'):al[t[0]]+=t[1]
  idx=[j for j,x in enumerate(rf) if x=='x']
  maps.append({i:[sum(x.isalpha() for x in s[:j+1]) if s[j].isupper() and (c!=69 or pp[i][j] in '89*') else 0 for c in (66,69,80) for j in [idx[c-1]]] for i,s in al.items()})
 out={}
 for i,s in seq.items():
  a,b=maps[0][i],maps[1][i]
  span=hits[i][0] if len(hits[i])==1 else 0
  site=s[a[1]-1] if a[1] and a[1]==b[1] else '-'
  interval=s[a[0]-1:a[2]+0] if a==b and min(a)>0 else ''
  out[i]=(span,site,interval,'C' in s,str(a),str(b))
 return out
def seqs(path):return {s.id:str(s.seq) for s in SeqIO.parse(path,'fasta')}
refs=seqs('../P059/refs.fa')
ref=seqs('ref.fa')['3TP9']
if len(sys.argv)==1:
 d=score(dict(refs,third=ref[365:]),'pilot')
 print(d)
 assert all(r[1]=='C' for r in d.values()) and ref[365+eval(d['third'][4])[1]-1:].startswith('CRTGGR')
 quit()
def dom(path):
 hits=defaultdict(list)
 for l in open(path):
  if l.startswith('#'):continue
  t=l.split();hits[t[0]].append((int(t[16])-int(t[15])+1,int(t[19]),int(t[20])))
 return hits
seq=seqs('../P059/data.fa')
a=pd.read_csv('../P059/calls.tsv',sep='\t')
hits=dom('neutral.dom')
subprocess.run('hmmsearch --cpu 1 --cut_ga --domtblout neutral.dom mask.hmm ../P059/data.fa >neutral.out',shell=True,check=True)
neu=dom('neutral.dom')
def ok(h):
 return len(h)==2 and h[0][2]<h[1][1] and min(i[0] for i in h)>=70 and abs(h[0][0]-h[1][0])<=20
a=a[a.b.map(lambda i:ok(hits[i]))].copy()
print('eligible envelopes',len(a))
s={k+str(j):seq[i][u-1:v] for j,i in a.b.items() for k,(_,u,v) in zip('mt',hits[i])}
d=score(s,'sens')
with open('sensma.fa','w') as f:
 for i,r in (refs|s).items():print('>'+i,r,sep='\n',file=f)
subprocess.run('mafft --auto --thread 1 sensma.fa >sensma.aln 2>sensma.log',shell=True,check=True)
al=seqs('sensma.aln')
cols={ [j for j,c in enumerate(al[i]) if c!='-'][80] for i in refs}
print('ref columns',cols)
for k in 'mt':
 for j,c in enumerate('span site interval any orig masked'.split()):a[k+c]=[d[k+str(i)][j] for i in a.index]
 a[k+'agree']=[len(cols)==1 and all(al[k+str(i)][j]!='-' and len(al[k+str(i)][:j+1].replace('-',''))==eval(d[k+str(i)][4])[1] for j in cols) for i in a.index]
 a[k+'frac']=[(s[k+str(i)].count('C')-(d[k+str(i)][1]=='C'))/(len(s[k+str(i)])-1) for i in a.index]
a['agree']=a.magree&a.tagree
a['neutral']=a.b.map(lambda i:ok(neu[i]))
a['base']=~a.many & a.tany
a['hit']=a.msite.ne('C') & a.tsite.eq('C')
a.to_csv('sensitivity.tsv',index=False,sep='\t')
print(pd.crosstab(a.msite,a.tsite))
x=a[a.msite.ne('-') & a.tsite.ne('-')]
print('mapped',len(x),x.genome.nunique(),x.order.nunique(),x.agree.mean(),x.hit.sum())
if len(x)<103 or x.order.nunique()<10 or x.genome.nunique()<30:quit()
for b in (x,x[x.quality],x[x.neutral],x[x.agree]):
 y=b.groupby(['order','genome'])[['hit','base','mfrac','tfrac']].mean().groupby('order').mean()
 print(len(b),len(y),y.mean().to_dict())
 if b is x:
  print(b.groupby('order').hit.agg(['size','sum','mean']))
  print('CI',np.quantile(np.random.default_rng(60).choice(y.hit,(20000,len(y))).mean(1),[.025,.975]),'min loo',(y.hit.sum()-y.hit.max())/(len(y)-1))
