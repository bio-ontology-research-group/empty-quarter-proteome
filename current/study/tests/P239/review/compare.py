import csv
rows=list(csv.DictReader(open('../pairs.tsv'),delimiter='\t'))
a=sorted((r['bin'],r['anchor'],r['near'],int(r['hit']=='True')) for r in rows)
b=sorted((x,y,z,int(w)) for x,y,z,w in csv.reader(open('matched.tsv'),delimiter='\t'))
assert a==b
print('all matched tuples agree',len(a))
keys={(x,y,z) for x,y,z,w in a}
print('bidirectional controls',sum((x,z,y) in keys for x,y,z in keys))
