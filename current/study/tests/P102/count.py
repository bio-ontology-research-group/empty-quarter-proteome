import csv,sys
print(sys.version)
def rows(path):return csv.DictReader(open(path),delimiter='\t')
t={r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in rows('../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
a=[r[0] for r in csv.reader(open('tests/P088/pairs.tsv'),delimiter='\t') if r[4]=='0']
b=[r['genome'] for r in rows('tests/P087/results.tsv') if r['treS']=='missing']
def ok(x,y,f,g):return x.split('__')[0]!=y.split('__')[0] and f==g and f!='f__'
assert ok('a','b','f__x','f__x') and not ok('a__1','a__2','x','x') and not ok('a','b','x','y')
assert len(set(a+b))==350
orders=set();n=0
for x in a:
 ylist=[y for y in b if ok(x,y,t[x][4],t[y][4])]
 print(x,*t[x][3:5],len(ylist))
 if ylist:n+=1;orders.add(t[x][3])
print(n,len(orders))
