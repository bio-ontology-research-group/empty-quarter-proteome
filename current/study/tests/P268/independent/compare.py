from pathlib import Path
from collections import defaultdict, Counter
from decimal import Decimal
import sys
print(sys.version)
d=Path('../analysis/sorting_draft/inputs')
p=Path(__file__).parent
def pairs(t,positive,strict):
    best={}
    for i in positive & t.keys():
        a,b,x=t[i]
        if x[0]!='d__Bacteria' or x[3]=='o__' or x[5]=='g__': continue
        for j in t.keys()-positive:
            c,e,y=t[j]
            if x!=y:continue
            if strict and (min(a,c)<90 or max(b,e)>=5 or abs(a-c)>5 or abs(b-e)>2):continue
            z=(abs(a-c)/5+abs(b-e)/2,i,j)
            best[x[3]]=min(z,best.get(x[3],z))
    return sorted(best.items())
Toy={k:(90,0,['d__Bacteria','','','o__test','',g]) for k,g in zip('abc',['g__X','g__Y','g__X'])}
assert pairs(Toy,{'a'},True)==[('o__test',(0,'a','c'))]
print('toy passed')
ex=set((d/'excluded_genomes.txt').read_text().split())
t={i:(Decimal(a),Decimal(b),s.split(';')[:6]) for i,a,b,s in [line.split('\t') for line in (d/'taxonomy_r232.tsv').read_text().splitlines()[1:]] if i not in ex}
R=set((p/'rod').read_text().split())
M=dict(line.split() for line in (p/'markers').read_text().splitlines())
assert (len(t),len(R),len(M))==(5437,82,18)
S=defaultdict(set)
selfhit=set()
for line in open(p/'genes'):
    k,v=line.split()
    if k==v:selfhit.add(k)
    S[k].add(v.split('::')[0])
L={k:set(v.split(',')) for k,_,v in [line.split() for line in open(p/'lists')]}
print('selfhits',len(selfhit),'all',len(S),'lists',len(L),'list mismatches',sum((v&t.keys())!=(S[k]&t.keys()) for k,v in L.items()))
assert selfhit==R|M.keys() and M.keys()<=L.keys()
assert all(v&t.keys()==S[k]&t.keys() for k,v in L.items())
rare=R-L.keys()
print('missing',len(rare),sorted(Counter(len(S[k]) for k in rare).items()))
assert max(len(S[k]) for k in rare)<5
def merge(keys):return set().union(*(S[k] for k in keys))&t.keys()
rem=merge(k for k in M if M[k]=='ko:K02420')-merge([min(R&M.keys(),key=lambda i:len(S[i]&t.keys()))])
print('residual',len(rem))
for name,keys in [('listed',R&L.keys()-M.keys()),('extra',rare),('all',R-M.keys())]:
    a=rem&merge(keys)
    print(name,len(a),sorted(Counter(t[i][2][3] for i in a).items()),sorted((k,len(rem&S[k])) for k in keys if rem&S[k]))
u={k:v for k,v in t.items() if k not in merge(M)}
print('remaining',len(u),'rod',len(merge(R)&u.keys()))
for flag in (False,True):
    z=pairs(u,merge(R),flag)
    print('strict',flag,len(z),z)
with open(p/'pairs.tsv','w') as f:
    for order,(score,g,h) in z:
        print(order,g,h,score,sep='\t',file=f)
