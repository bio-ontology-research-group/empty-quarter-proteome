import csv,collections,sys
print(sys.version)
v={r['genome']:r for r in csv.DictReader(open('../P064/results.tsv'),delimiter='\t') if r['abc']=='True'}
def local(r,c,i):return r['contig']==c and abs(int(r['idx'])-int(i))<=5
t=dict(contig='a',idx='10')
assert local(t,'a',5) and not local(t,'b',10) and not local(t,'a',16)
d=collections.defaultdict(list)
for line in open('ask'):
 g,c,i,*_=line.split('\t')
 if g in v:d[g].append(local(v[g],c,i))
print(len(v),len(d),sum(map(any,d.values())))
m=[g for g in d if len(d[g])==2 and sum(d[g])==1]
print(len(m),collections.Counter(v[g]['order'] for g in m))
open('matched','w').writelines(g+'\n' for g in sorted(m))
