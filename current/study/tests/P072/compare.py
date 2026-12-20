import csv
rows={(v['family'],v['contrast']):v for v in csv.DictReader(open('tests/P072/counts.tsv'),delimiter='\t')}
seen=set()
for line in open('tests/P072/independent/output.txt'):
 if ' ko:' not in line: continue
 f,k,c,e,s,n,_,a,_,b=line.split()
 v=rows[f,c]
 prefix='matched' if e=='True' else 'full'
 assert [v[j] for j in ('ko','soil','remaining',prefix+'_carriers',prefix+'_groups')]==[k,s,n,a,b]
 seen.add((f,c,e))
assert len(seen)==34
assert len({f for f,c in rows if int(rows[f,c]['remaining'])<=3})==15
print('34 comparisons agree')
