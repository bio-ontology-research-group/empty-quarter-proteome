import csv
rows=list(csv.reader(open('tests/P074/audit.tsv'),delimiter='\t'))[1:]
other=[x.rstrip().split('\t') for x in open('tests/P074/independent/output') if '\t' in x]
assert len(rows)==len(other)==33
for a,b in zip(rows,other):
 assert a[:4]==b[:4] and (a[-1]=='1')==(b[-1]=='True')
print('33 matched records')
