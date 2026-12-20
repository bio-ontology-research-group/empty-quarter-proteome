import csv,math
def fits(length,end):return length-end>=19
assert fits(150,131) and not fits(150,132)
rows=[]
d={a[0]:list(map(int,[a[2],a[17],a[18]])) for a in map(str.split,open('../P043/allga.dom')) if a[0]!='#'}
for r in csv.DictReader(open('../P116/results.tsv'),delimiter='\t'):
 if int(r['reverse']):continue
 n,start,end=d[r['id']]
 assert start==int(r['start'])
 rows.append([r['id'],r['order'],int(r['pick']),int(r['both']),start-1,n-end,int(fits(n,end))])
with open('lengths.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow('id order pick both before after fits'.split());w.writerows(rows)
for group in [rows,[x for x in rows if x[2]],[x for x in rows if x[3]]]:
 a=[x[5] for x in group]
 print(len(group),len(set(x[1] for x in group)),min(a),max(a),'before',sum(x[4]>=19 for x in group),'after',sum(x[6] for x in group),'relaxed',sum(t>=9 for t in a))
 if len(group)==20:
  print('Wilson upper if zero',3.8416/(20+3.8416))
  print('delete',set(sum(y[5]>=9 for y in group if y[1]!=x[1]) for x in group))
