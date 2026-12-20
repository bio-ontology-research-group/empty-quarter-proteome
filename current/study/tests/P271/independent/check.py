from pathlib import Path
import csv,gzip
from collections import defaultdict,Counter
from statistics import median
base=Path(__file__).resolve().parent
def measure(q):
    def gap(a,b):
        x,y=sorted((a,b))
        return y[0]-x[1]-1
    l,f,r=[gap(a,b) for a,b in zip(q,q[1:])]
    return f,f-(l+r)/2
q=[(1,9),(20,28),(27,35),(50,58)]
assert measure(q)==measure([(100-y,100-x) for x,y in q])==(-2,-14)
assert measure([(i,i+8) for i in range(1,41,10)])==(1,0)
genes={}
with gzip.open(base/'../../P058/window.gz','rt') as stream:
    for g,c,i,x,y,s,key,*_ in csv.reader(stream,delimiter='\t'):
        if g+'::'+c+'_'+i!=key: continue
        assert genes.setdefault(key,(int(x),int(y),s))==(int(x),int(y),s)
strata=defaultdict(lambda:defaultdict(dict))
seen=set()
with open(base/'../../P270/data.tsv') as stream:
    for order,g,a,b,tag,_,length,raw in csv.reader(stream,delimiter='\t'):
        assert g not in seen
        seen.add(g)
        prefix,num=a.rsplit('_',1)
        d={'+':1,'-':-1}[genes[a][2]]
        keys=[prefix+'_'+str(int(num)+i*d) for i in (-1,0,1,2)]
        assert keys[2]==b and genes[b][2]==genes[a][2]
        if not all(k in genes for k in keys):continue
        quartet=[genes[k] for k in keys]
        if any((y-x+1)%3 for x,y,s in quartet):continue
        score=measure(quartet)
        if not strata:
            print('pilot',g,quartet,score)
            assert score==(65,-82)
        assert score[0]==int(raw)
        orient=''.join('S' if s==genes[a][2] else 'O' for x,y,s in quartet[::3])
        strata[order,orient]['Usp' if tag=='Usp' else 'other'][g]=score
matched={k:v for k,v in strata.items() if len(v)==2}
orders=sorted(set(k[0] for k in matched))
counts=Counter()
with open(base/'eligible.tsv','w') as f:
    for k,v in sorted(matched.items()):
        for group,genomes in sorted(v.items()):
            counts[group]+=len(genomes)
            for genome in sorted(genomes):print(*k,group,genome,sep='\t',file=f)
        print(*k,len(v['Usp']),len(v['other']))
print(len(seen),sum(len(w) for v in strata.values() for w in v.values()),len(matched),len(orders),counts)
if len(orders)<10 or min(counts.values())<20:raise SystemExit('STOP')
for i in [0,1]:
    def center(w):return median(x[i] for x in w.values())
    effects=[median(center(v['other'])-center(v['Usp']) for k,v in matched.items() if k[0]==o) for o in orders]
    deleted=[median(effects[:j]+effects[j+1:]) for j in range(len(orders))]
    print(i,list(zip(orders,effects)),median(effects),sum(x>0 for x in effects),min(deleted),max(deleted))
