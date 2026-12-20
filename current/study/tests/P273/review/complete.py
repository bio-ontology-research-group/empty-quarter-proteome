import sys,gzip,csv,math,itertools as it,statistics as st,collections as co
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
from pathlib import Path
audit=list(csv.DictReader(open('../../P050/audit.tsv'),delimiter='\t'))
order={r['genome']:r['order'] for r in audit}
focal={r['gene'] for r in audit}
def length(row):
 return (1+int(row[4])-int(row[3]))//3-1
def sigma(row):
 return row[11]=='COG4941' or 'Sigma70' in row[14]
E=co.defaultdict(list)
seen=set()
for k,rows in it.groupby(csv.reader(gzip.open('../../P052/bins.gz','rt'),delimiter='\t'),lambda x:tuple(x[:2])):
 assert k not in seen
 seen.add(k)
 d={int(r[2]):r for r in rows}
 for i,r in d.items():
  g,sgn,gene,fam=r[0],r[5],r[6],r[7]
  if "--exact" in sys.argv and r[14]!="YCII":continue
  if gene in focal or r[11]!='COG3795' or 'YCII' not in r[14].split(',') or not 100<=length(r)<=214:continue
  t=1 if sgn=='+' else -1
  if i-t not in d or i+t not in d:continue
  u,v=d[i-t],d[i+t]
  if sigma(u) or 'COG3795' in [u[11],v[11]]:continue
  if sigma(v) and not(v[11]=='COG4941' and v[5]==sgn and v[14]=='Sigma70_r2,Sigma70_r4_2' and length(v)>=300):continue
  E[g,fam].append((gene,int(sigma(v)),length(r),fam))
def match(ok):
 by=co.defaultdict(lambda:[[],[]])
 for (g,f),rows in E.items():
  x=[r for r in rows if ok(r[0])]
  if len({r[1] for r in x})==1:
   by[g][x[0][1]].append(min(x))
 pairs=[(g,a,b) for g,(A,B) in by.items() for a,b in it.product(A,B) if max(a[2],b[2])*5<=6*min(a[2],b[2])]
 print('pairs,genomes,orders,genes',len(pairs),len(set(g for g,a,b in pairs)),len(set(order[g] for g,a,b in pairs)),len({x[0] for g,a,b in pairs for x in [a,b]}))
 return pairs
print('raw',sum(map(len,E.values())))
initial=match(lambda gene:True)
if not Path('../corrected/members.gz').exists():quit()
want={x[0]:x[2] for y in E.values() for x in y}
AA='ACDEFGHIKLMNPQRSTVWY'
seq={}
for r in SeqIO.parse(gzip.open('../corrected/members.gz','rt'),'fasta'):
 if r.id in want and r.seq:
  s=str(r.seq).removesuffix('*')
  assert len(s)==want[r.id]
  if 'partial=00' in r.description and set(s)<=set(AA):
   assert r.id not in seq
   seq[r.id]=s
print('QC valid',len(seq),len(want))
pairs=match(seq.__contains__)
ref={r.id[-4:]:str(r.seq) for r in SeqIO.parse('../refs.fa','fasta')}
M=substitution_matrices.load('BLOSUM62')
G,L=[Align.PairwiseAligner(mode=m,substitution_matrix=M,open_gap_score=-11,extend_gap_score=-1) for m in ['global','local']]
def features(s):return [math.log(len(s))]+[s.count(a)/len(s) for a in AA]
def norm(s):return sum(M[a,a] for a in s)
def calc(s):
 def compare(t):
  z=math.sqrt(norm(s)*norm(t))
  return G.score(s,t)/z,-math.dist(features(s),features(t)),L.score(s,t)/z
 def best(ids):return list(map(max,zip(*(compare(ref[i]) for i in ids.split()))))
 return [u-v for u,v in zip(best('3806 5447 6405'),best('0748 4376 7130'))]
for k,v in ref.items():assert all((x>0)==(k in ('3806','5447','6405')) for x in calc(v))
def win(a,b):return ((a>b)+(a>=b))/2
assert win(0,0)==.5
scores={x[0]:calc(seq[x[0]]) for g,a,b in pairs for x in (a,b)}
def report(j,drop=None):
 gs=co.defaultdict(list)
 for g,a,b in pairs:
  if drop not in (a[3],b[3]):gs[g].append(win(scores[a[0]][j],scores[b[0]][j]))
 byorder=co.defaultdict(list)
 for g,z in gs.items():byorder[order[g]].append(st.mean(z))
 means={o:st.mean(z) for o,z in byorder.items()}
 print('metric',j,drop,len(gs),st.mean(means.values()),means)
 loo=[st.mean(v for o,v in means.items() if o!=k) for k in means]
 print('loo',min(loo),max(loo))
for j in range(3):report(j)
freq=co.Counter(f for g,f in {(g,x[3]) for g,a,b in pairs for x in (a,b)})
drop=min(freq,key=lambda f:(-freq[f],f))
print('top',drop,freq[drop])
report(0,drop)
import pandas as pd
p=pd.read_csv('../results.csv')
assert set(zip(p.gene_x,p.gene_y))=={(a[0],b[0]) for g,a,b in pairs}
for row in csv.DictReader(open('../scores.csv')):
 assert all(abs(float(row[k])-x)<1e-10 for k,x in zip(['global','composition','local'],scores[row['']]))
print('all matches and scores agree')
