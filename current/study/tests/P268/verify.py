from pathlib import Path
import math,ast
d=Path('tests/P268')
pairs=[s.split() for s in (d/'pairs.tsv').read_text().splitlines()[1:]]
assert [x[:3] for x in pairs]==[x.split()[:3] for x in (d/'independent/pairs.tsv').read_text().splitlines()]
scores=[s.split(' ',1) for s in (d/'independent/scores').read_text().splitlines() if s.startswith('o__')]
for j,(o,a,b,c,e) in enumerate(pairs):
 for i in [0,1]:
  k,s=scores[j+14*i]
  assert k==o
  assert ast.literal_eval(s.replace(') (','),('))==tuple(tuple(map(int,x[2*i:2*i+2])) for x in [c,e])
p=sum(math.comb(10,x) for x in (9,10))/1024
assert sum(c.startswith('11') and not e.startswith('11') for _,_,_,c,e in pairs)==9
assert sum(e.startswith('11') for _,_,_,c,e in pairs)==1
assert sum(c.endswith('11') for _,_,_,c,e in pairs)==12 and all(e.endswith('11') for *_,e in pairs)
print('14 pairs and 112 calls agree. Exact upper tail',p,'required',math.ceil(.75*14))
