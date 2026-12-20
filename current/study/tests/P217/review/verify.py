from collections import Counter,defaultdict
import csv
rows=list(csv.DictReader(open('../../P215/calls.tsv'),delimiter='\t'))
copies=Counter(x['genome'] for x in rows)
hits=defaultdict(list)
for l in open('../dom'):
 if l.startswith('#'):continue
 a=l.split()
 assert a[4]=='PF02754.22' and float(a[7])>=20.6 and float(a[13])>=11.8
 if 5*int(a[17])>3*int(a[2]) and (int(a[16])-int(a[15])+1)*5>=3*int(a[5]):hits[a[0]].append((int(a[17]),int(a[18])))
print('reverse hits',sum(i.startswith('rev_') for i in hits))
orders=defaultdict(lambda:defaultdict(Counter))
near=defaultdict(list)
for r in rows:
 p=set(r['pfam'].split(','))
 if p-{'CCG'}!={'FAD_binding_4','FAD-oxidase_C','Fer4_8'}:continue
 found=sorted(hits[r['gene']])
 assert len(found)<=2 and (len(found)<2 or found[0][1]<found[1][0])
 label='CCG' in p
 o=r['order']
 if copies[r['genome']]==1 and len(o)>3:orders[o][label][len(found)]+=1
 if r['M']=='True':near[label].append((o,len(found),r['genome']))
for label,vals in near.items():print(label,Counter((o,n) for o,n,g in vals),len(set(g for o,n,g in vals)))
both=[o for o in orders if len(orders[o])==2]
passes=[]
for o in sorted(both):
 print(o,dict(orders[o]))
 if min(c[2]/c.total() for c in orders[o].values())>=.8:passes.append(o)
print('passes',passes)
