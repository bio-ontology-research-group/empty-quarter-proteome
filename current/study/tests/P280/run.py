import csv,gzip,random,subprocess,sys,Bio
from Bio import SeqIO
print(sys.version,Bio.__version__)
rows=[x for f in ['discovery','evaluation'] for x in csv.DictReader(open('../P279/'+f+'.tsv'),delimiter='\t') if x['pos']=='-2']
seq={}
for r in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
 if not r.seq: family=r.id;continue
 assert r.id not in seq
 seq[r.id]=family,r
S={}
for i,x in enumerate(rows):
 f,r=seq[x['gene']]
 a,b,d=map(int,r.description.split(' # ')[1:4])
 s=str(r.seq).rstrip('*')
 assert f==x['family'] and d== (1 if x['strand']=='+' else -1)
 assert 'partial=00' in r.description and b-a+1==int(x['length'])==3*(len(s)+1) and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
 S[str(i)]=s
assert len(S)==16
def scan(tag,D):
 with open(tag+'.fa','w') as o:
  for i,s in D.items():print('>'+i,s,sep='\n',file=o)
 subprocess.run(['hmmsearch','--max','--cut_ga','--domtblout',tag+'.tbl','model',tag+'.fa'],stdout=open(tag+'.log','w'),check=True)
 hits={}
 for l in open(tag+'.tbl'):
  if l.startswith('#'):continue
  t=l.split()
  hits[t[0]]=max(hits.get(t[0],0),int(t[16])-int(t[15])+1)
 return hits
i=next(str(j) for j,x in enumerate(rows) if x['pfam']=='DUF378')
print(i,S[i])
p=scan('pilot',{i:S[i],'reverse':S[i][::-1]})
print(p)
if len(sys.argv)>1:quit()
rng=random.Random(280)
D=S.copy()
for i,s in S.items():
 D['reverse'+i]=s[::-1]
 for k in range(100):
  z=''
  for j in range(0,len(s),10):
   b=list(s[j:j+10]);rng.shuffle(b);z+=''.join(b)
  D[f'c{i}_{k}']=z
h=scan('all',D)
print('control passes',[i for i in h if i not in S and h[i]>=42])
with open('results.tsv','w') as o:
 print(*rows[0],'aa','span','pass',sep='\t',file=o)
 for i,s in S.items():
  x=rows[int(i)]
  print(*x.values(),len(s),h.get(i,0),int(h.get(i,0)>=42),sep='\t',file=o)
  print(i,x['order'],x['pfam'],len(s),h.get(i,0))
