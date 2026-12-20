import gzip,random,subprocess,sys,Bio
from Bio import SeqIO
print(sys.version,Bio.__version__,flush=True)
B=open('ids').readline().strip()
D={q:(g,f,'SBP_bac_11' in a.split(',')) for g,q,f,a in map(str.split,open('roster'))}
assert len(D)==sum(1 for _ in open('roster'))
with gzip.open('members.gz','rt') as h:R=SeqIO.to_dict(SeqIO.parse(h,'fasta'))
assert R.keys()==D.keys()
ref={};other={}
for q,(g,f,d) in D.items():
 r=R[q]
 if d and 'partial=00;' in r.description:
  (ref if f==B else other)[q]=str(r.seq).rstrip('*')
print(len(D),len(ref),len(other),flush=True)
def write(d,path):
 with open(path,'w') as h:
  for q,s in d.items():print('>'+q,s,sep='\n',file=h)
write(ref,'ref.fa')
def run(d,p):
 write(d,p+'.fa')
 subprocess.run(['blastp','-query',p+'.fa','-subject','ref.fa','-max_target_seqs','10000','-evalue','1e-5','-outfmt','6 qseqid sseqid nident length gaps qlen slen','-out',p+'.tsv'],check=True)
def hits(p):
 for l in open(p+'.tsv'):
  q,t,*a=l.split();i,n,g,x,y=map(int,a)
  if i*10>=7*n and 5*(n-g)>=4*max(x,y):yield q,t
if sys.argv[1]=='pilot':
 q=next(iter(ref));s=ref[q]
 a={l.split()[0] for l in open('../P173/replay.log') if '\t' in l}
 run({q:s,'shuffle':''.join(random.Random(174).sample(s,len(s))),**{x:other[x] for x in sorted(a)}},'pilot')
 z=set(hits('pilot'));print(set(x for x,y in z))
 assert (q,q) in z and {x for x,y in z}==a|{q}
else:run(other,'search')
