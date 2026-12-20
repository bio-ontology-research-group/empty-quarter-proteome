import csv,gzip
def rows(f):return list(csv.DictReader(open(f),delimiter='\t'))
cov={g:int(k)/int(n) for g,n,k in csv.reader(open('coverage'),delimiter='\t')}
f={r['g'] for r in rows('../P062/results.tsv') if r['use']=='True'}
assert min(cov[g] for g in f)>=.2
s={r['g'] for r in rows('cases.tsv')}
flanks={(g,c,int(i)) for g,c,i,_ in csv.reader(gzip.open('flanks.gz','rt'),delimiter='\t')}
hits=set()
for r in csv.reader(gzip.open('../P062/genes.gz','rt'),delimiter='\t'):
 g,c,i=r[:3]
 if g in s and r[7]!=open('../P044/ids').read().strip() and 'K00405' in r[13]:
  print(g,i,int(r[4])-int(r[3])+1,r[13:15])
  assert all((g,c,int(i)+k) in flanks for k in (-1,0,1))
  hits.add(g)
assert len(hits)==4
print(len(cov),min(cov[g] for g in f))
contigs={r['g']:r['c'] for r in rows('../P062/results.tsv')}
z=[r for r in rows('calls.tsv') if r['g'] in hits]
assert len(z)==4 and all(r['c']!=contigs[r['g']] for r in z)
print('All four on other contigs')
