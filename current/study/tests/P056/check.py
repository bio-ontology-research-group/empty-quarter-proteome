from Bio import SeqIO
from collections import defaultdict
import gzip,subprocess
members={j:k for k,j in map(str.split,open('members'))}
complete=set()
observed={}
with open('seq.fa','w') as w:
 for a in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
  if not a.seq:
   k=a.id;continue
  observed[a.id]=k
  if 'partial=00;' in a.description:complete.add(a.id)
  print('>'+a.id,a.seq,'>rev'+a.id,a.seq[::-1],sep='\n',file=w)
assert members==observed and len(members)==4295
print('complete',len(complete))
def search(mode):
 subprocess.run([mode,'--cut_ga','--domtblout',mode+'.tbl','profiles','seq.fa'],stdout=subprocess.DEVNULL,check=True)
 h=defaultdict(lambda:defaultdict(list))
 for line in open(mode+'.tbl'):
  if line.startswith('#'):continue
  t=line.split()
  i,p,l=(0,4,5) if mode=='hmmsearch' else (3,1,2)
  assert not t[i].startswith('rev')
  if 2*(int(t[16])-int(t[15])+1)>=int(t[l]):
   h[t[i]][t[p][:7]].append((int(t[17]),int(t[18])))
 return {i for i in complete if any(x[1]<y[0] for x in h[i]['PF20730'] for y in h[i]['PF04239'])}
good=search('hmmsearch')
assert good==search('hmmscan')
print('dual',len(good))
open('dual','w').writelines(i+'\n' for i in sorted(good))
c=defaultdict(set)
for i in good:c[i.split('::')[0]].add(members[i])
for k in open('ids').read().split():
 if k.endswith(('::58Sr1_736255_2','::59PRr1_90562_69')):
  print(k,sum(v==k for i,v in members.items() if i in good),sum(k in v for v in c.values()),sum(k in v and len(v)>1 for v in c.values()))
