import re,csv
p='../../../analysis/sorting_draft/inputs/'
tips=set(re.findall(r'[(,]([^():,]+):',open(p+'bac120.tree').read()))
hits=[r for r in csv.DictReader(open('../P058/copies.tsv'),delimiter='\t') if r['f']=='True' and r['hit']=='1']
print('tree absences',sum(r['g'] not in tips for r in hits))
assert sum(r['g'] not in tips for r in hits)==22
for a,b in [('orders','primary'),('ceiling','relaxed')]:
 lines=open(a+'.tsv').readlines()[1:]
 assert [s.replace('True','1').replace('False','0') for s in lines]==open('independent/'+b+'.tsv').readlines()
 print(a,len(lines),'orders agree')
z=list(csv.DictReader(open('eligible.tsv'),delimiter='\t'))
assert len(set(r['g'] for r in z))==len(z)==165
assert len(set(r['partner'] for r in z))==25
