import csv
def rows(f):return csv.DictReader(open(f),delimiter='\t')
t={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[4] for r in rows('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
p={r['downID']:r['other'] for r in rows('../P123/local.tsv')}
m={g:c for c,g in map(str.split,open('members'))}
assert len(p)==56 and all(m[g]==c for g,c in p.items())
def mag(g):return g.split('::')[0]
a=[(c,t[mag(i)],i,j) for i,c in p.items() for j in m.keys()-p.keys() if m[j]==c and mag(i)!=mag(j) and t[mag(i)]==t[mag(j)]]
print(len(m),len(a),*[len(set(x[k] for x in a)) for k in range(4)])
for x in sorted(a):print(*x)
