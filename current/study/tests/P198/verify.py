import csv
D=set(open('direct').read().split())
def mag(i):return i.split('::')[0]
G=set(map(mag,D))
controls=set(open('controls').read().split())
assert D=={r['gene'] for r in csv.DictReader(open('results.tsv'),delimiter='\t') if r['mag'] in controls}
a=[r for r in csv.DictReader(open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t') if r['genome'] in G]
print(len(D),len(G),len({r['canonical_gtdb_r232_classification'].split(';')[3] for r in a}))
assert len(a)==len(G)
mx=0
for l in open('ind.blast'):
 q,n,m,p,x,y=l.split()
 if sum('-' not in (i,j) for i,j in zip(x,y))>=.8*max(int(n),int(m)):mx=max(mx,float(p))
print('max identity among coverage passing relaxed hits',mx)
assert mx<70
