from Bio import SeqIO
from collections import defaultdict, Counter
import gzip,sys,glob,subprocess
tax={x[0]:x[3].strip().split(';') for x in (l.split('\t') for l in open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'))}
seq={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(gzip.open('members.gz','rt'),'fasta') if 'partial=00' in r.description and not set(str(r.seq).rstrip('*'))-set('ACDEFGHIKLMNPQRSTVWY')}
def lineage(i):return tax[i.split('::')[0]]
orders={}
for i in sorted(seq):
 o=lineage(i)[3]
 if len(o)>3:orders.setdefault(o,i)
ctrl={r.id:str(r.seq) for f in ['ref.fa']+sorted(glob.glob('../../literature/P066/*.fa')) for r in SeqIO.parse(f,'fasta')}
assert len(ctrl)==4
pre=sys.argv[1]
sample=list(orders.values())
test=ctrl|({'pilot':seq[sample[0]]} if pre=='pilot' else seq)
s=str(SeqIO.read('ref.a2m','fasta').seq)
cols=[sum(not c.islower() for c in s[:j+1]) for j in range(len(s)) if s[j].isupper() and len(s[:j+1].replace('-','')) in (114,116,325,327)]
print(len(seq),len(sample),sample[0],cols)
h=open('sbt.hmm').readlines()
for c in cols:
 j=28+3*(c-1)
 t=h[j].split()
 assert int(t[0])==c
 h[j]=' '.join(t[:1]+h[26].split()+t[21:])+'\n'
open('mask.hmm','w').writelines(h)
with open(pre+'.fa','w') as f:
 for i,s in test.items():print('>'+i,s,'>rev'+i,s[::-1],sep='\n',file=f)
subprocess.run(['hmmsearch','--seed','42','--cpu','1','--cut_ga','--domtblout',pre+'.dom','sbt.hmm',pre+'.fa'],stdout=subprocess.DEVNULL,check=True)
dom=defaultdict(list)
for l in open(pre+'.dom'):
 if l.startswith('#'):continue
 t=l.split()
 assert not t[0].startswith('rev')
 dom[t[0]].append((int(t[16])-int(t[15])+1)/308)
def align(model):
 f=pre+model+'.sto'
 subprocess.run(['hmmalign','-o',f,model+'.hmm',pre+'.fa'],check=True)
 a=defaultdict(str);p=defaultdict(str);rf=''
 for l in open(f):
  t=l.split()
  if l.startswith('#=GC RF '):rf+=t[-1]
  elif l.startswith('#=GR'):p[t[1]]+=t[-1]
  elif len(t)==2 and not l.startswith('#'):a[t[0]]+=t[1]
 idx=[j for j,c in enumerate(rf) if c=='x']
 return {i:[(a[i][idx[c-1]],sum(v.isalpha() for v in a[i][:idx[c-1]+1]),p[i][idx[c-1]]) for c in cols] for i in test}
a,b=map(align,['sbt','mask'])
calls={}
for i in test:
 ok=len(dom[i])==1 and dom[i][0]>=.8 and all(x[:2]==y[:2] and x[0].isupper() and x[2] in '89*' and y[2] in '89*' for x,y in zip(a[i],b[i]))
 calls[i]=''.join(x[0] for x in a[i]) if ok else '?'
 if pre=='pilot':print(i,dom[i],a[i],b[i],calls[i])
assert calls['ref']=='SSDS' and '?' not in [calls[i] for i in ctrl]
if pre=='pilot':quit()
with open('calls.tsv','w') as f:
 for i in seq:print(i,lineage(i)[1],lineage(i)[3],int(i in sample),calls[i],sep='\t',file=f)
print(Counter(calls[i] for i in seq),Counter(calls[i] for i in sample))
for unit in [1,3]:
 groups=set(lineage(i)[unit] for i in sample)
 prop=[]
 for g in groups:
  v=[calls[i] for i in sample if lineage(i)[unit]!=g]
  prop.append(v.count('SSDS')/len(v))
 print(len(groups),min(prop),max(prop))
