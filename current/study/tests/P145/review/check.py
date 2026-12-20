import csv
from collections import defaultdict, Counter
from pathlib import Path
src=Path(__file__).resolve().parents[2]
def rows(file):
    with open(src/file) as f:
        yield from csv.DictReader(f, delimiter='\t',quoting=csv.QUOTE_NONE)
def key(r):
    return r['genome'],r['contig'],r['focal_index']
def recover(w):
    centers={key(r) for r in w if int(r['offset'])==0 and 'ko:K06720' in r['ko'].split(',')}
    local=defaultdict(list)
    for r in w:
        if key(r) in centers and 1<=abs(int(r['offset']))<=5 and 'ko:K10674' in r['ko'].split(','):
            local[r['genome']].append(r['gene'])
    return local
pilot=[dict(genome='a',contig='b',focal_index=i,offset=j,ko='ko:'+k,gene=g)
       for i,j,k,g in [(1,0,'K06720','c'),(3,0,'K06720','e'),(1,1,'K10674','d'),(3,-1,'K10674','d'),(3,6,'K10674','f')]]
assert recover(pilot)['a']==['d','d']
w=list(rows('P040/windows'))
local=recover(w)
bins=[r for r in rows('P041/counts.tsv') if int(r['c'])]
assert len(bins)==637
assert set(r['genome'] for r in bins)=={key(r)[0] for r in w if int(r['offset'])==0 and 'ko:K06720' in r['ko'].split(',')}
for r in bins:
    hits=local[r['genome']]
    assert len(hits)==int(r['local'])
    r['n']=int(r['d'])
    r['h']=len(set(hits))
    assert r['n']>=r['h']
def audit(sub):
    a=[r for r in sub if r['n']]
    b=sum(not r['h'] for r in a)
    d=sum(r['n'] for r in a)
    m=sum(r['n']-r['h'] for r in a)
    u=sum(r['n'] for r in a if not r['h'])
    return 100*(m/d-b/len(a)), b,len(a),m,d,u,m-u,sum(0<r['h']<r['n'] for r in a)
print('gap pp, bins missed, bins positive, genes missed, genes total, missed in undetected, missed in detected, partial bins')
print(audit(bins))
print(audit(r for r in bins if r['pass90']=='1'))
orders={r['order'] for r in bins if r['order'] not in ('','o__')}
leave=[(audit(r for r in bins if r['order']!=o),o) for o in orders]
print(len(leave),min(leave),max(leave))
print(Counter((r['n'],r['h']) for r in bins))
print('pairs',sum(map(len,local.values())))
