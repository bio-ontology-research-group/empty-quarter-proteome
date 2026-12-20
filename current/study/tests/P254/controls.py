import gzip,csv,statistics
from collections import defaultdict,Counter
from pathlib import Path
base=Path('../../../analysis')
raw=base/'revision/order/raw'
m,l,v=open('../P028/panel').read().split()
R={r['gene'].split('::')[0]:r for r in csv.DictReader(open('rows.tsv'),delimiter='\t') if r['status']=='test'}
labels={}
for line in gzip.open(base/'sorting_draft/inputs/og_annot.tsv.gz','rt'):
 a=line.split('\t')
 if a[5]!='-':labels[a[0]]=a[5]
B=gzip.open(raw/'strand.gz','rb').read()
G={g.encode() for g in R}
D={}
with gzip.open(raw/'cluster.gz','rb') as stream:
 for line,b in zip(stream,B,strict=True):
  f,k=line.split()
  if k.split(b'::')[0] in G:D[k.decode()]=(f.decode(),1 if b==49 else -1)
C=defaultdict(list);counts=Counter()
with open('controls.tsv','w') as out:
 for k,(f,s) in D.items():
  if f==v or labels.get(f)!='SPW':continue
  g=k.split('::')[0]
  a,i=k.rsplit('_',1);p=a+'_'+str(int(i)-s)
  h,t=D.get(p,('.',0))
  status='edge' if not t else 'ranked' if h==m else 'test'
  counts[status]+=1
  y=int(t==s and 'VKOR' in labels.get(h,'-').split(','))
  print(k,f,s,p,h,t,labels.get(h,'-'),status,y,sep='\t',file=out)
  if status=='test':C[g].append(y)
print(counts,len(C),Counter(R[g]['order'] for g in C))
