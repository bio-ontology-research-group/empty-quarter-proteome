import gzip,csv
from collections import Counter
p='../../../analysis/sorting_draft/inputs/'
a,b=open('ids').read().split()
idx=a.partition('::')[0]
def check(x,y):
 return len(x&y),len(x-y),len(y-x)
assert check({1,2},{2,3})==(1,1,1) and check({1},{2})==(0,1,1)
T={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open(p+'taxonomy_r232.tsv'),delimiter='\t')}
ex=set(open(p+'excluded_genomes.txt').read().split())
D={r[0]:set(r[2].split(','))-ex for r in csv.reader(gzip.open(p+'og_by_species.tsv.gz','rt'),delimiter='\t') if r[0] in [a,b]}
for k in (a,b):
 assert D[k]=={g.split('::')[0] for i,g in map(str.split,open('hits')) if i==k}-ex
assert idx in D[a]&D[b]
for omit in (set(),{idx}):
 x,y=D[a]-omit,D[b]-omit
 print(len(x),len(y),check(x,y),Counter(T[i] for i in x&y))
assert sorted(line.split()[:2] for line in open('master'))==sorted(line.split() for line in open('hits'))
