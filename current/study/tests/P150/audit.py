import csv,gzip
from collections import Counter
p='../analysis/sorting_draft/inputs/'
tax={x['genome']:x['canonical_gtdb_r232_classification'].split(';') for x in csv.DictReader(open(p+'taxonomy_r232.tsv'),delimiter='\t')}
markers={l.split()[0] for l in open('tests/P149/calls') if l.split()[1:3]==['RD','same_batch']}
bins={i:s.split(',') for i,n,s in map(str.split,gzip.open(p+'og_by_species.tsv.gz','rt')) if i in markers}
assert len(bins)==2
for k in (3,4,5):
 a,b=[Counter(tax[g][k] for g in bins[i]) for i in sorted(bins)]
 print('missing',a.pop('g__',0),b.pop('g__',0))
 print(k,a.total(),b.total(),len(a),len(b),[(t,a[t],b[t]) for t in sorted(a.keys()&b.keys())])
assert (a.total(),b.total(),len(a),len(b))==(30,42,15,15)
shared=a.keys()&b.keys()
assert (len(shared),sum(a[i] for i in shared),sum(b[i] for i in shared))==(3,5,7)
x=[i.split('::')[0] for i,g,n in map(str.split,open('tests/P150/windows')) if n=='6']
assert len(x)==16 and len(set(x))==14
print(Counter(o for o,g in {(tax[i][3],tax[i][5]) for i in x}))
