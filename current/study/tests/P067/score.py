from match import *
from statistics import mean
import numpy as np
def partner(s):
 t=set(s.split(','))
 return (bool(t&{'HlyD_3','HlyD_D23'}),'OEP' in t)
def score(strand,sides):
 return sorted(partner(s) for d,s in sides if strand==d)==[(False,True),(True,False)]
toy=[('+','HlyD_3'),('+','OEP')]
assert score('+',toy) and not score('-',toy) and not score('+',toy[:1]) and not score('+',[toy[0],('-','OEP')])
print('pilot passed',np.__version__)
def call(i):
 r=p[i]
 return int(score(r[5],[(w[key(r,d)][5],w[key(r,d)][14]) for d in (-1,1)]))
def strict(a,b):
 if p[a][:2]==p[b][:2] and abs(int(p[a][2])-int(p[b][2]))<=2:return False
 x,y=map(Counter,(seq[a],seq[b]))
 return sum(abs(x[k]/len(seq[a])-y[k]/len(seq[b])) for k in x.keys()|y.keys())<=.1
def run(rows,tag):
 f=defaultdict(list);g=defaultdict(list);o=defaultdict(list)
 with open(tag+'.tsv','w') as out:
  for order,gen,a,b in rows:
   f[order,gen,a].append(call(b))
   print(order,gen,a,b,call(a),call(b),sep='\t',file=out)
 for (order,gen,a),v in f.items():g[order,gen].append(call(a)-mean(v))
 for (order,gen),v in g.items():o[order].append(mean(v))
 print(tag,len(f),len(g),len(o))
 for k,v in sorted(o.items()):print(k,len(v),mean(v))
 for group in [set(orders)-set(orders[2::3]),orders[2::3],orders]:
  x=[mean(o[k]) for k in sorted(group) if k in o]
  if x:print(len(x),mean(x),np.percentile(np.random.default_rng(67).choice(x,(10000,len(x))).mean(axis=1),[2.5,97.5]))
run(pairs,'primary')
run([x for x in pairs if strict(*x[2:])],'strict')
with open('flanks','w') as out:
 for i in sorted({i for x in pairs for i in x[2:]}):
  for d in (-1,1):print(i,d,*w[key(p[i],d)],file=out,sep='\t')
