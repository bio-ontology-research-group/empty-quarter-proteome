import csv
def rows(f):return csv.DictReader(open(f+'.tsv'),delimiter='\t')
ref={r['gene']:r['near'] for r in rows('../P243/panel') if r['copies']=='1'}
hit={x[0] for l in open('review/single.dom') if not l.startswith('#') for x in [l.split()] if int(x[16])-int(x[15])>=63}
def read(f):return dict((x[0],x[1]) for x in map(str.split,open('review/'+f+'.tsv')))
a,b=read('original'),read('nearest')
assert set(a)==set(b)
print(len(a),sum(a[i]!=b[i] for i in a),sum((ref[a[i]] in hit)!=(ref[b[i]] in hit) for i in a))
