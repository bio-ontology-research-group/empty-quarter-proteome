from Bio.Align import substitution_matrices
from Bio import SeqIO
import numpy as np,csv
m=substitution_matrices.load('BLOSUM62')
s={x.id:str(x.seq) for x in SeqIO.parse('input.fa','fasta')}
start={x[0]:int(x[19]) for x in map(str.split,open('PF06210.dom')) if x[0]!='#'}
def flank(x):
 return ''.join(s[x][start[x]-1-i] for i in range(44,5,-1))
orders={}
for r in csv.reader(open('../P118/proteins.tsv'),delimiter='\t'):
 if 'PF00027;' in r[2]:orders.setdefault(r[1].split(' (order)')[0].split(', ')[-1],[]).append(r[0])
ids=list(map(min,orders.values()))
assert len(ids)==11
seed=set(open('../../literature/P119/prior/seed_ids.txt').read().split())
print('training overlap',seed.intersection(ids))
def enc(w):return [m.alphabet.index(x) for x in w]
profile=np.asarray(m)[[enc(flank(x)) for x in ids]].sum(axis=0)
def score(w):return profile[np.arange(39),enc(w)].sum()
out=open('counts.tex','w')
for label in ['external','western']:
 shifts=np.zeros(39)
 seen=set()
 wins=[]
 for order,x,y,k,d,w,v,*z in csv.reader(open(label+'.tsv'),delimiter='\t'):
  assert w==flank(x) and order not in seen
  seen.add(order)
  assert v==s[y][int(k)-44:int(k)-5]
  a,b,c=map(score,[w,w[::-1],v])
  assert np.allclose([a,b,c],np.array(z,float)*11)
  wins.append(a>max(b,c))
  if x in seed:print('seed',x,wins[-1])
  shifts+=[score(w[i:]+w[:i]) for i in range(39)]
 print(label,sum(wins),len(seen),'rank',1+sum(shifts[1:]>=shifts[0]),'best left rotation',shifts.argmax(),shifts)
 print(r'\newcommand{\duf'+label+'}{'+str(sum(wins))+' of '+str(len(seen))+'}',file=out)
x=next(x for x in s if x.endswith('::38Sr1_431454_16'))
print(x,start[x],score(flank(x)),score(flank(x)[::-1]))
