from pathlib import Path
from fractions import Fraction as F
base=Path(__file__).resolve().parents[2]/'P110'
def contrast(rows,minimum=False):
    weights=[min(n,m) if minimum else 1 for a,n,b,m in rows]
    return sum(w*(F(a,n)-F(b,m)) for w,(a,n,b,m) in zip(weights,rows))/sum(weights)
for minimum in (False,True):
    assert contrast([(2,4,1,2)],minimum)==0
    assert contrast([(9,9,1,1),(0,1,0,9)],minimum)==0 and F(9,10)-F(1,10)==F(4,5)
species=[s.split() for s in (base/'species').read_text().splitlines()]
anyhit=set((base/'confirmed').read_text().split())
strict={s.split()[0] for s in (base/'results.tsv').read_text().splitlines()[1:] if s.split()[7]=='1'}
assert strict<=anyhit<={r[0] for r in species} and len({r[0] for r in species})==90
groups=[{g:o for g,d,o,q in species if d==v} for v in '10']
shared=sorted(set(groups[0].values())&set(groups[1].values())-{'?'})
for hits in [anyhit,strict]:
    def count(orders=None):
        out=[]
        for group in groups:
            ids={g for g,o in group.items() if orders is None or o in orders}
            out.extend((len(ids&hits),len(ids)))
        return tuple(out)
    print('all, shared',count(),count(shared))
    rows=[count([o]) for o in shared]
    for o,r in zip(shared,rows):
        print(o,r,float(contrast([r])))
    for drop in ['none']+shared:
        keep=[r for o,r in zip(shared,rows) if drop!=o]
        print('omit',drop,*[float(contrast(keep,m)) for m in (False,True)])
