import csv,collections,gzip,sys,Bio
from Bio import SeqIO
print(sys.version,Bio.__version__)
def paired(s,t,i,f):return s==t and i==(-1 if s=='+' else 1) and f.endswith('::F33PRr1_1456961_16')
r='::F33PRr1_1456961_16'
assert paired('-','-',1,r) and not paired('-','+',1,r)
w=collections.defaultdict(dict)
for x in csv.DictReader(open('../P210/loci'),delimiter='\t'):
 if x['focal_family'].endswith('::F27Dr1_263647_7'):
  w[x['genome'],x['contig'],x['focal_index']][int(x['offset'])]=x
d={x['gene']:x for x in csv.DictReader(open('../P215/calls.tsv'),delimiter='\t')}
s=SeqIO.to_dict(SeqIO.parse(gzip.open('../P216/panel.gz','rt'),'fasta'))
assert set(d)==set(s) and len(d)==len(w)==847
p=set(); good=set(); G=collections.defaultdict(set)
for a in w.values():
 k=a[0]['gene']; x=d[k];G[x['genome']].add(k)
 if any(paired(x['strand'],y['strand'],i,y['family']) for i,y in a.items()):p.add(k)
 seq=str(s[k].seq).removesuffix('*')
 if {-1,1}<=a.keys() and 'partial=00' in s[k].description and '*' not in seq and abs(len(seq)-int(x['bp'])/3)<=1:good.add(k)
print(len(p),len(G))
assert len(p)==252 and len(G)==754
C=collections.Counter();pairs=[]
for g,A in G.items():
 if not A&p or len(A)<2:continue
 C['multi with pair']+=1
 if len(A&p)!=1:continue
 C['unique']+=1
 k,=A&p;o=d[k]['order']
 if len(o)<=3 or k not in good or not (A-p)&good:continue
 C['complete']+=1
 delta,b=min((abs(int(d[j]['bp'])-int(d[k]['bp'])),j) for j in (A-p)&good)
 if 10*delta<=int(d[k]['bp']):pairs.append((g,o,k,b))
print(C,'matched',len(pairs),len(set(x[1] for x in pairs)))
H=collections.defaultdict(list)
for l in open('../P217/dom'):
 if l.startswith('#'):continue
 a=l.split();assert not a[0].startswith('rev_')
 i,j,b,e=map(int,a[15:19])
 if j-i>=50 and 5*b>3*int(a[2]):H[a[0]].append((b,e))
def two(k):return any(y<u for x,y in H[k] for u,v in H[k])
discord=collections.Counter()
with open('matched.tsv','w') as f:
 for g,o,k,b in pairs:
  diff=two(k)!=two(b)
  print(g,o,k,b,diff,sep='\t',file=f)
  if diff:discord[o]+=1
print(discord,sum(discord.values()),len(discord))
if sum(discord.values())<10 or len(discord)<6:print('STOP')
