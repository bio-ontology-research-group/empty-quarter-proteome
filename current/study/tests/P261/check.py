import csv,collections
def single(ids):
 return {g for g,n in collections.Counter(ids).items() if n==1}
def binid(s):return s.split('::')[0]
assert single(map(binid,['a::1','b::1','b::2']))=={'a'}
a=list(csv.DictReader(open('tests/P259/rows.tsv'),delimiter='\t'))
b=[r for r in csv.DictReader(open('tests/P027/calls.tsv'),delimiter='\t') if r['f']=='M14']
x=single(binid(r['gene']) for r in a)&single(r['g'] for r in b)
print(len(a),len(b),len(x),sorted({r['order'] for r in b if r['g'] in x}))
