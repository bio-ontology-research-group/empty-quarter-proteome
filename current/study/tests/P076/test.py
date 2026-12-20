from Bio import SeqIO
from collections import Counter
import subprocess
seq={r.id:str(r.seq) for r in SeqIO.parse('panel.fa','fasta')}
def call(rows):
 best={}
 for role,score,x,y in rows:
  if min(x,y)>=.75:best[role]=max(score,best.get(role,0))
 s=sorted(best,key=best.get,reverse=True)
 return (s[0] if s and (len(s)==1 or best[s[0]]-best[s[1]]>=10) else '-'),best
assert call([('F',100,1,1),('G',90,1,1)])[0]=='F'
assert call([('F',100,1,.74),('G',90,1,1),('E',81,1,1)])[0]=='-'
def nearest(q,targets,d):
 a=sorted((d(seq[q],seq[t]),t[-1]) for t in targets)
 return a[0][1] if a[0][0]!=a[1][0] else '-'
def comp(a,b):return sum(abs(a.count(c)/len(a)-b.count(c)/len(b)) for c in sorted(set(a+b)))
print('query call length composition qualified_scores')
for org in ('stm','bbu','bsu'):
 Q=[i for i in seq if i.startswith(org)]
 T=[i for i in seq if i not in Q]
 for f,ids in [('query',Q),('train',T)]:
  open(f+'.fa','w').writelines('>'+i+'\n'+seq[i]+'\n' for i in ids)
 subprocess.run(['blastp','-query','query.fa','-subject','train.fa','-seg','yes','-max_hsps','1','-outfmt','6 qseqid sseqid bitscore qstart qend sstart send','-out',org+'.tsv'],check=True)
 hits={q:[] for q in Q}
 for line in open(org+'.tsv'):
  q,t,s,a,b,c,d=line.split()
  assert t in T
  hits[q].append((t[-1],float(s),(int(b)-int(a)+1)/len(seq[q]),(int(d)-int(c)+1)/len(seq[t])))
 for q in Q:
  role,scores=call(hits[q])
  print(q,role,nearest(q,T,lambda a,b:abs(len(a)-len(b))),nearest(q,T,comp),scores)
