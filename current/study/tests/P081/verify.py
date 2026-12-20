import gzip,csv,math
from Bio import Align,SeqIO
from Bio.Align import substitution_matrices
from functools import cache
D={r['gene_n']:r for r in csv.DictReader(open('../P053/targets'),delimiter='\t')}
S={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(gzip.open('../P053/members.gz','rt'),'fasta') if r.id in D and len(r.seq)}
B=set(d['g'] for k,d in D.items() if len(S[k])<300)
T=list(csv.DictReader(open('pairs'),delimiter='\t'))
bad={r['gene_x'] for r in T if int(r['n_x'])<300}
assert len(bad)==4 and all(D[k]['g'] in B for k in bad)
print('flank comparisons involving affected ranked calls',sum(bool(set(r.values())&bad) for r in csv.DictReader(open('../P054/matches.csv'))))
A=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
@cache
def self(k):return A.score(S[k],S[k])
for exclude in [set(),B]:
 Q={k:d for k,d in D.items() if d['g'] not in exclude}
 wins=[]
 for g in sorted(set(d['g'] for d in Q.values())):
  scores={k:max(A.score(S[k],S[h])/math.sqrt(self(k)*self(h)) for h,r in Q.items() if r['f']=='True' and r['order']!=d['order']) for k,d in Q.items() if d['g']==g}
  assert max(scores.values())<.8
  wins.append([D[k]['f'] for k in scores if scores[k]==max(scores.values())]==['True'])
 print(len(Q),len(wins),sum(wins))
