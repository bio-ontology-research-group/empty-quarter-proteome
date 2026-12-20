"""From project root: python3 tests/P077/review.py > tests/P077/review.log"""
import gzip, csv, sys
from pathlib import Path
from collections import defaultdict, Counter
from itertools import combinations
import networkx as nx

base = Path(__file__).resolve().parents[1]
focus = '30PRr3__self_SemiBin_152_sub::30PRr3_1046076_3'
y, s = 'COG3795', 'COG4941'

def scan(row):
    for i, (direction, gene, family, cog) in row.items():
        if family != focus or cog != y:
            continue
        j = i + {'+':1, '-':-1}[direction]
        if j not in row or row[j][0] != direction or row[j][-1] != s:
            continue
        controls = set()
        for k in range(min(i,j)-5, max(i,j)+6):
            if k in row:
                _, _, f, c = row[k]
                if f not in ('','-') and c not in (y,s):
                    controls.add(f)
        yield gene, controls

def census(sets):
    graph = nx.Graph()
    for a,b in combinations(sorted(sets),2):
        if sets[a] & sets[b]:
            graph.add_edge(a,b)
    pairs = nx.max_weight_matching(graph,maxcardinality=True)
    # Exhaustive check of small graphs, independent of the matching algorithm.
    if graph.number_of_edges() <= 15:
        k = len(pairs)
        assert len(set().union(*pairs)) == 2*k
        assert all(len(set().union(*edges)) < 2*(k+1)
                   for edges in combinations(graph.edges, k+1))
    return len(sets), graph.number_of_edges(), len(pairs)

toy = {6:('+','A',focus,y),7:('+','B','sig',s),1:('-','C','a','-'),
       12:('+','D','b','-'),13:('+','E','c','-'),8:('+','F','d',y),
       9:('+','G','e',s),10:('+','H','-','-')}
assert list(scan(toy)) == [('A',{'a','b'})]
assert list(scan({14-i:('-' if d=='+' else '+',g,f,c) for i,(d,g,f,c) in toy.items()})) == [('A',{'a','b'})]
assert not list(scan({6:toy[6]}))
assert not list(scan({**toy,6:('+','A','other',y)}))
assert census({'a':{'a'},'b':{'a'},'c':{'a'},'d':{'other'}})==(4,3,1)
print(sys.version, nx.__version__, 'toy checks passed')
orders, expected = {}, set()
with open(base/'P050/audit.tsv') as handle:
    for r in csv.DictReader(handle, delimiter='\t'):
        assert orders.setdefault(r['genome'],r['order']) == r['order']
        if r['next']=='pair':
            expected.add((r['genome'],r['gene']))
rows = defaultdict(dict)
with gzip.open(base/'P052/bins.gz','rt') as handle:
    for line in handle:
        a = line.rstrip('\n').split('\t')
        row = rows[a[0],a[1]]
        i = int(a[2])
        assert i not in row
        row[i] = a[5],a[6],a[7],a[11]

sets = defaultdict(set)
seen = set()
for (g,ctg), row in rows.items():
    for gene, controls in scan(row):
        assert (g,gene) not in seen
        seen.add((g,gene))
        sets[g].update(controls)
assert seen == expected and len(seen)==39
print('loci',len(seen),'genomes',len(sets))
print('order genomes eligible_pairs maximum_disjoint')
total = Counter()
for order in sorted({orders[g] for g in sets}):
    assert order.startswith('o__') and len(order)>3
    n,e,m = census({g:v for g,v in sets.items() if orders[g]==order})
    print(order,n,e,m)
    total.update(genomes=n,possible=n*(n-1)//2,eligible=e,matching=m,represented=int(m>0))
print('within',dict(total))
print('unrestricted',*census(sets))
