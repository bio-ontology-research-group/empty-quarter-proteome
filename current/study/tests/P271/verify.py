from pathlib import Path
import ast,collections
a=sorted(r.split() for r in Path('matched.tsv').read_text().splitlines())
b=sorted([g,o,s,str(int(u=='Usp'))] for o,s,u,g in map(str.split,Path('independent/eligible.tsv').read_text().splitlines()))
assert a==b and len(set(x[0] for x in a))==96
assert sorted(collections.Counter(x[1] for x in a).values()).count(2)==3
l=Path('log').read_text().splitlines()
for k,line in enumerate(Path('independent/results.txt').read_text().splitlines()[-2:]):
 assert dict(ast.literal_eval(line[2:line.index(']')+1]))==ast.literal_eval(l[2+2*k].split(' ',1)[1])
 assert line.endswith(l[3+2*k])
print('All matched genomes, strata, estimates and deletion ranges agree')
