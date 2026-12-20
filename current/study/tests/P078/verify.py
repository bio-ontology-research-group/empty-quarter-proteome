import gzip,csv,collections,math,functools,statistics
from Bio import pairwise2
from Bio.Align import substitution_matrices
m=substitution_matrices.load('BLOSUM62')
@functools.cache
def selfscore(s):return sum(m[x,x] for x in s)
def score(s,t):
 return pairwise2.align.globalds(s,t,m,-11,-1,score_only=True)/math.sqrt(selfscore(s)*selfscore(t))
D={r['gene_n']:r for r in csv.DictReader(open('../P053/targets'),delimiter='\t')}
S={}
for line in gzip.open('../P053/members.gz','rt'):
 if line.startswith('>'):
  k=line.split()[0][1:]
  if len(line.split())==1:k=None
  if k in D:
   assert 'partial=00' in line
   S[k]=''
 elif k in D:S[k]+=line.strip().rstrip('*')
assert len(S)==216
drop={D[k]['g'] for k,s in S.items() if len(s)<300}
R=list(csv.DictReader(open('results.csv')))
for end in ['N','C']:
 seq={k:(s[:150] if end=='N' else s[-150:]) for k,s in S.items() if D[k]['g'] not in drop}
 assert len(seq)==176
 wins=[]
 for r in R:
  if r['end']!=end or r['subset']!='all':continue
  test=[k for k in seq if D[k]['g']==r['g']]
  ref=[k for k in seq if D[k]['order']!=r['order'] and D[k]['f']=='True']
  scores={k:max(score(seq[k],seq[j]) for j in ref) for k in test}
  assert max(scores.values())<.90
  win,=[k for k in scores if scores[k]==max(scores.values())]
  ok=int(D[win]['f']=='True')
  assert ok==float(r['align'])
  if not ok:print('error',r['g'],sorted((v,D[k]['f']) for k,v in scores.items()))
  wins.append(ok)
 print(end,sum(wins),len(wins))
