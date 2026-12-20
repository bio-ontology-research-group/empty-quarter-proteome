import re,csv
orders={x['order'][3:] for x in csv.DictReader(open('../P031/calls.tsv'),delimiter='\t')}
def exp(s):return 'ECO:0000269' in s
assert exp('LIPID 20; /evidence="ECO:0000269"') and not exp('TRANSMEM 18..38; /evidence="ECO:0000255"')
for f,i in [('lipid',3),('transmem',2)]:
 rows=list(csv.reader(open('ft_'+f+'.tsv'),delimiter='\t',quoting=csv.QUOTE_NONE))[1:]
 good=[x for x in rows if exp(x[i])]
 print(f,len(rows),len(good))
 print(good[0][0],good[0][i][:160])
 print({o:sum(o+' (order)' in x[1] for x in good) for o in sorted(orders)})
 print(sorted(set(re.findall(r'([^,]+) \(order\)',','.join(x[1] for x in good)))))
single=[x for x in good if not x[4] and x[2].count('TRANSMEM')==1 and (m:=re.match(r'TRANSMEM (\d+)\.\.(\d+)',x[2])) and int(m[1])<=20 and int(m[2])<=45]
print(len(single),set(re.findall(r'([^,]+) \(order\)',','.join(x[1] for x in single))))
