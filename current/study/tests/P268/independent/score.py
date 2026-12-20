from pathlib import Path
import scipy
from scipy.stats import binomtest
from collections import defaultdict, Counter
p=Path(__file__).parent
d=Path('../analysis/sorting_draft/inputs')
u={line.split()[0] for line in (d/'taxonomy_r232.tsv').read_text().splitlines()[1:]}-set((d/'excluded_genomes.txt').read_text().split())
def rows(f):
    for line in open(p/f):yield line.strip().split()
a={k:(ko,set(dom.split(','))) for k,ko,dom in rows('annot')}
s=defaultdict(set)
selfhit=set()
for k,g in rows('osgenes'):
    if k==g:selfhit.add(k)
    s[k].add(g.split('::')[0])
l={k:set(v.split(',')) for k,_,v in rows('oslists')}
print(scipy.__version__,len(a),len(selfhit),len(l),sum((v&u)!=(s[k]&u) for k,v in l.items()),max(len(s[k]) for k in a.keys()-l.keys()))
assert selfhit==a.keys() and all((v&u)==(s[k]&u) for k,v in l.items()) and max(len(s[k]) for k in a.keys()-l.keys())<5
sets=defaultdict(set)
freq=Counter()
for k,(ko,dom) in a.items():
    if ko=='ko:K02390' and 'FlaE' not in dom:continue
    if ko=='ko:K02410' and not {'FliG_N','FliG_M','FliG_C'}<=dom:continue
    sets[ko].update(s[k]&u)
    freq[ko]+=1
print(sorted(freq.items()))
for x,y in [('ko:K02390','ko:K02410'),('ko:K01803','ko:K00873')]:
    scores=[]
    for o,i,j,dist in rows('pairs.tsv'):
        ab,cd=[(g in sets[x],g in sets[y]) for g in (i,j)]
        scores.append((int(all(ab)),int(all(cd))))
        print(o,ab,cd)
    n=len(scores)
    v=[b-c for b,c in scores]
    z=v.count(1)
    w=v.count(-1)
    print(Counter(scores),z/n,sum(v)/n,min((sum(v)-e)/(n-1) for e in v),binomtest(z,n).proportion_ci())
    if z+w:print(binomtest(z,z+w,alternative='greater'),binomtest(z,z+w).proportion_ci())
