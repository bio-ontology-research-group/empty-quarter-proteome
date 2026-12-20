from collections import Counter,defaultdict
import csv,gzip,statistics as st
from pathlib import Path
base=Path('../../../analysis')
raw=base/'revision/order/raw'
inp=base/'sorting_draft/inputs'
m,l,v=open('../P028/panel').read().split()
def score(s,t,label):
 return int(s==t and 'VKOR' in label.split(','))
assert score(1,1,'VKOR') and not score(1,-1,'VKOR') and not score(-1,-1,'SPW')
def genome(g):return g.split('::')[0]
def prev(g,s):
 c,i=g.rsplit('_',1)
 return c+'_'+str(int(i)-s)
Q={x[1:].strip() for x in open('../P028/q.fa') if x.startswith('>')}
S={}
for x in gzip.open('../P028/members.gz','rt'):
 if x.startswith('>'):
  if ' # ' not in x:f=x[1:].strip()
  elif f==v:S[x[1:].split()[0]]=int(x.split()[6])
assert len(S)==140 and len(Q)==138 and Q<=S.keys()
W={prev(g,s) for g,s in S.items()}|set(S)
known={}
for r in csv.DictReader(gzip.open(base/'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t'):
 if r['focal_family']==m:known[r['gene']]=r
labels={}
for line in gzip.open(inp/'og_annot.tsv.gz','rt'):
 a=line.rstrip('\n').split('\t')
 if a[5]!='-':labels[a[0]]=a[5]
assert labels[m]=='VKOR' and labels[v]=='SPW'
for f in [m,v]:
 print(f,Counter(r['pfam'] for r in known.values() if r['family']==f))
 assert any(r['pfam']==labels[f] for r in known.values() if r['family']==f)
pilot=next(g for g in Q if prev(g,S[g]) in known and known[prev(g,S[g])]['family']==m)
assert known[prev(pilot,S[pilot])]['strand']==('+' if S[pilot]==1 else '-')
print('pilot',pilot,flush=True)
B=gzip.open(raw/'strand.gz','rb').read()
assert set(B)=={49,45}
D={}
Wb={g.encode() for g in W};vb=v.encode()
with gzip.open(raw/'cluster.gz','rb') as stream:
 for i,(line,b) in enumerate(zip(stream,B,strict=True)):
  f,g=line.split()
  if g in Wb or f==vb:
   k=g.decode()
   assert k not in D
   D[k]=(f.decode(),1 if b==49 else -1)
assert {g:s for g,(f,s) in D.items() if f==v}==S
assert D[prev(pilot,S[pilot])]==(m,S[pilot])
for g in D.keys()&known.keys():
 assert D[g]==(known[g]['family'],1 if known[g]['strand']=='+' else -1)
print(i+1,'genes',len(D.keys()&known.keys()),'shortlist checks')
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3][3:] for r in csv.DictReader(open(inp/'taxonomy_r232.tsv'),delimiter='\t')}
ex=set(open(inp/'excluded_genomes.txt').read().split())
n=Counter(map(genome,S))
orders=defaultdict(list)
counts=Counter()
hits=Counter()
with open('rows.tsv','w') as out:
 print('gene order strand upstream family orientation label status hit'.replace(' ','\t'),file=out)
 for g,s in sorted(S.items()):
  a=genome(g);o=tax[a];p=prev(g,s);f,t=D.get(p,('.',0));label=labels.get(f,'-')
  status=next((k for k,y in [('partial',g not in Q),('multi',n[a]!=1),('excluded',a in ex),('unnamed',not o),('edge',not t),('ranked',f==m)] if y),'test')
  counts[status]+=1
  h=score(s,t,label)
  print(g,o,s,p,f,t,label,status,h,sep='\t',file=out)
  if status=='test':
   orders[o].append((h,int(h or (s==t and label=='-'))))
   if h:hits[f]+=1
print(counts,hits)
for j in range(2):
 rates=[st.mean(x[j] for x in group) for group in orders.values()]
 drops=[st.mean(rates[:i]+rates[i+1:]) for i in range(len(rates))]
 print(j,len(rates),sum(r>0 for r in rates),st.mean(rates),min(drops),max(drops))
