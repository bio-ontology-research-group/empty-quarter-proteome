import gzip,csv,collections,sys
print(sys.version)
T={r['']:r for r in csv.DictReader(open('../P108/bins.tsv'),delimiter='\t')}
D=set(open('../P109/retained').read().split())
F='48Sr2__self_SemiBin_567::48Sr2_1756395_2'
S=set()
for l in gzip.open('../P108/bins.gz','rt'):
 r=l.split('\t')
 if r[7]==F and 'ko:K06720' in r[13].split(','):S.add(r[0])
assert len(S&D)==45
for s in (S&D,S-D):
 print(len(s),collections.Counter(T[g]['order'] for g in sorted(s)),sum(T[g]['quality']=='True' for g in s))
with open('species','w') as f:
 for g in sorted(S): print(g,int(g in D),T[g]['order'] or '?',int(T[g]['quality']=='True'),file=f)
