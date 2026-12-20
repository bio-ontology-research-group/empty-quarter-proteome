from Bio import Align,SeqIO
from Bio.Align import substitution_matrices
import csv
def pdb(k):
 return str(next(SeqIO.parse('../../literature/P158/'+k+'.pdb','pdb-seqres')).seq)
ref=pdb('1llu')
def mapper(g):
 return Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-g,extend_gap_score=-.5)
methods=list(map(mapper,[10,12]))
def score(s):
 positions=[]; metrics=[]
 for m in methods:
  a=m.align(ref,s)[0]
  x,y=a.indices
  pairs=((x>=0)&(y>=0)).sum()
  identity=a.counts().identities/pairs
  positions.append(tuple(int(y[x==i-1][0])+1 for i in [44,67,154]))
  metrics.append((float(identity),float(pairs/len(ref))))
 p,q=positions
 valid=p==q and min(p)>0 and all(i>=.25 and c>=.7 for i,c in metrics)
 return (''.join(s[i-1] for i in p) if valid else '?',p,q,metrics)
if __name__=='__main__':
 downstream=next(r['sequence'] for r in csv.DictReader(open('../P020/calls.tsv'),delimiter='\t') if r['complete']=='True')
 for k,s in [(k,pdb(k)) for k in ['1llu','4w6z','1ykf','1qor']]+[('down',downstream),('rev',ref[::-1])]:
  print(k,score(s))
