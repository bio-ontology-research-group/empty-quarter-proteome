import pandas as pd
exec(open('../P159/pairs.py').read().split('pairs=[]')[0])
tax=pd.read_csv('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',sep='\t').set_index('genome').canonical_gtdb_r232_classification
c=[]
for g,r in by.items():
 if markers[g] or len(r)!=2 or not all(i[1] for i in r):continue
 a,b=sorted(r,key=lambda i:(len(i[2]),i[0]))
 c.append((tax[g].split(';')[3],a[0],b[0],a[2],b[2]))
csv.writer(open('control.tsv','w'),delimiter='\t').writerows(sorted(c))
print(fam,len(c),collections.Counter(r[0] for r in c).most_common(20))
for o,x,y,a,b in csv.reader(open('../P159/pairs.tsv'),delimiter='\t'):
 print(o,len(b)-len(a),sum(p==o and abs(len(a)-len(u))<=10 and abs(len(b)-len(v))<=10 and abs(len(b)-len(a)-len(v)+len(u))<=3 for p,_,_,u,v in c))
