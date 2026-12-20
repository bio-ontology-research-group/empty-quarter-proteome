"""From tests/P241 run python3 review/estimates.py single then repeat with both."""
from csv import DictReader
from collections import defaultdict
from statistics import mean
from fractions import Fraction
import sys
which=sys.argv[1]
assert which in ['single','both']
rows=[r for r in DictReader(open('coverage.tsv'),delimiter='\t') if r['matched']=='1']
hits=set()
def load(group):
    subset=[r for r in rows if (r['copies']=='1')==(group=='single')]
    for line in open(group+'.dom'):
        if line.startswith('#'):
            continue
        t=line.split()
        assert t[4]=='PF01638.24'
        if int(t[16])-int(t[15])>=63:
            hits.add(t[0])
    return subset

def score(label,data):
    bins=defaultdict(set)
    focal=defaultdict(set)
    pairs=defaultdict(list)
    for r in data:
        bins[r['order']].add(r['bin'])
        focal[r['bin']].add(r['focal'])
        pairs[r['focal']].append((r['near'] in hits,r['other'] in hits))
    estimates=[]
    for o,B in sorted(bins.items()):
        estimate=[sum(Fraction(p[k],len(B)*len(focal[b])*len(pairs[i])) for b in B for i in focal[b] for p in pairs[i]) for k in (0,1)]
        estimates.append(estimate)
    differences=[a-b for a,b in estimates]
    loo=[(sum(differences)-v)/(len(differences)-1) for v in differences]
    print(label,'pairs focal bins orders',len(data),len(pairs),len(focal),len(bins),'percent focal alt diff omission range',*[round(100*float(v),5) for v in [*map(mean,zip(*estimates)),mean(differences),min(loo),max(loo)]])
    print('positive negative tied orders',sum(v>0 for v in differences),sum(v<0 for v in differences),differences.count(0))
    print('unique neighbour hits / total',[(len(ids & hits),len(ids)) for ids in [{r[key] for r in data} for key in ('near','other')]])
score('single',load('single'))
if which=='both':
    score('multi',load('multi'))
    score('combined',rows)
    score('unflagged',[r for r in rows if r['flag']=='False'])
    score('extra',[r for r in rows if r['diag']=='1'])
    import gzip
    wanted={r[k] for r in rows for k in ('near','other')}
    with gzip.open('members.gz','rt') as f:
        source={h.strip()[1:]:s.strip() for h,s in zip(f,f) if h.strip()[1:] in wanted}
    for group in ('single','multi'):
        names={r[k] for r in rows if (r['copies']=='1')==(group=='single') for k in ('near','other')}
        with open(group+'.fa') as f:
            assert {h.strip()[1:]:s.strip() for h,s in zip(f,f)}=={i:source[i] for i in names}
    calls=list(DictReader(open('results.tsv'),delimiter='\t'))
    assert len(calls)==len(rows)
    assert all(str(r[k] in hits)==r[c] for r in calls for k,c in [('near','A'),('other','B')])
    print('sequences agree',len(source),'calls agree',2*len(calls))
