import pandas as pd,sys,gzip,subprocess,Bio
from Bio import SeqIO
print(sys.version,pd.__version__,Bio.__version__)
d=pd.read_table('../P053/targets').set_index('gene_n')
p=pd.read_table('../P081/pairs')
p=p[(p.n_x<300)&(p.n_y<300)]
a=pd.read_table('../P052/copies.tsv').query('hit==1').set_index('gene_n')
assert len(a)==280 and a.index.is_unique and a.pf_n.eq('Sigma70_r2,Sigma70_r4_2').all()
S={}
for file in ['../P053/members.gz','../P081/members.gz']:
 for r in SeqIO.parse(gzip.open(file,'rt'),'fasta'):
  i=r.id
  if not len(r.seq) or i not in set(d.index)|set(p.gene_y):continue
  assert i not in S and 'partial=00' in r.description
  s=S[i]=str(r.seq).removesuffix('*')
  b,c=map(int,r.description.split(' # ')[1:3])
  assert set(s)<=set('ACDEFGHIKLMNPQRSTVWY') and c-b+1==3*(len(s)+1)
  if i in d.index:assert (b,c)==(a.at[i,'start_n'],a.at[i,'end_n'])
  else:assert (b,c)==tuple(p.set_index('gene_y').loc[i,['start_y','end_y']])
assert len(S)==220
L=[i for i in d.index if len(S[i])>=300]
Q=[i for i in d.index if i not in L]+list(p.gene_y)
assert len(L)==209
def order(i):return d.at[i if i in d.index else p.set_index('gene_y').at[i,'gene_x'],'order']
def search(name,seq):
 with open(name+'.fa','w') as f:
  for i,s in seq.items():print('>'+i,s,sep='\n',file=f)
 subprocess.run(['hmmsearch','--max','--cut_ga','--domtblout',name+'.tbl','models',name+'.fa'],stdout=open(name+'.log','w'),check=True)
 hits={i:[[],[]] for i in seq}
 for l in open(name+'.tbl'):
  if l.startswith('#'):continue
  x=l.split()
  if 2*(int(x[16])-int(x[15])+1)>=int(x[5]):hits[x[0]][int(x[3].endswith('4_2'))].append(tuple(map(int,x[17:19])))
 return hits
def both(h):return any(b<c for a,b in h[0] for c,e in h[1])
i=max(L,key=lambda i:len(S[i]))
h=search('pilot',{i:S[i],'rev':S[i][::-1]})
print(h)
assert both(h[i]) and not both(h['rev'])
if 'pilot' in sys.argv:quit()
seq=dict(S)
seq.update({'rev'+i:s[::-1] for i,s in S.items()})
def refs(i):return [j for j in L if order(i)==order(j) and i.split('::')[0]!=d.at[j,'g']]
for i in Q:
 for j in refs(i):
  n=len(S[i])
  seq['N'+i+'|'+j]=S[j][:n]
  seq['C'+i+'|'+j]=S[j][-n:]
h=search('all',seq)
assert not any(both(h['rev'+i]) for i in S)
print('backwards',sum(both(h[i][::-1]) for i in S))
for o in ['all']+sorted(set(map(order,Q))):
 r=[j for j in L if o=='all' or order(j)==o]
 k=sum(both(h[j]) for j in r)
 print(o,k,len(r))
 assert k>=.9*len(r)>0
for i in Q:
 print(i,order(i),d.at[i,'f'] if i in d.index else 'extra',len(S[i]),h[i],both(h[i]),len(refs(i)),*[sum(both(h[t+i+'|'+j]) for j in refs(i)) for t in 'NC'])
