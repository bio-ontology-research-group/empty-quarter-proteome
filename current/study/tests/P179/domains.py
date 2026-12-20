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
ref=seqs('ref3.fa')['3TP9']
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
seq=seqs('data.fa')
a=pd.read_table('eligible.tsv')
with open('both.fa','w') as w:
 for i,s in seq.items():print('>'+i,s,'>rev'+i,s[::-1],sep='\n',file=w)
subprocess.run('hmmsearch --cpu 1 --cut_ga --domtblout data.dom ../P059/rh.hmm both.fa >data.out',shell=True,check=True)
hits=dom('data.dom')
assert not any(k.startswith('rev') for k in hits)
def ok(h):
 return len(h)==2 and h[0][2]<h[1][1] and min(i[0] for i in h)>=70 and abs(h[0][0]-h[1][0])<=20
a['n']=a.b.map(lambda i:len(hits[i]))
a['pair']=a.b.map(lambda i:ok(hits[i]))
print(pd.crosstab(a.order,a.n),a.pair.sum())
a.to_csv('domains.tsv',sep='\t',index=False)
print(a[a.pair].nunique())
