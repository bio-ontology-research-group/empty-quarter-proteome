import csv,collections
def score(t):
    assert len(t)==50
    h,i=max((sum(c in 'AVILMFWY' for c in t[j:j+19]),-j) for j in range(32))
    i=-i
    return h,i,'PW' in t,h>=12 and 'PW' in t[i+7:i+13]
rows=[r for r in csv.DictReader(open('../P020/calls.tsv'),delimiter='\t') if r['complete']=='True']
s=rows[0]['tail']
assert score(s)==(14,18,True,True) and not score(s.replace('W','A'))[-1]
groups=collections.defaultdict(list)
with open('counts.tsv','w') as f:
 for r in rows:
    t=r['sequence'][-50:]
    assert t==r['tail']
    h,i,p,x=score(t)
    print(r['id'],h,i,int(p),int(x),sep='\t',file=f)
    for k in ['all',r['order'],r['product']]:
        groups[k].append((1,h>=12,p,x))
for k,v in groups.items():print(k,*map(sum,zip(*v)))
