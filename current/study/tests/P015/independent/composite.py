from verify import *
def process(path,pairs,length):
    spans=defaultdict(lambda:defaultdict(set))
    queries=defaultdict(set)
    long=defaultdict(set)
    n=0
    with open(path) as stream:
        for line in stream:
            g,t,i,c,q,l,a,b,e,s=line.split()
            n+=1
            assert float(i)>=30 and float(c)>=70 and float(e)<=1e-5
            assert int(q)==length[g] and 1<=int(a)<=int(b)<=int(l)
            f=pairs[g]
            spans[f][t].add((int(a),int(b)))
            queries[f].add(g)
            if int(l)*2>=3*int(q): long[f].add(t)
    print(path,n,'rows')
    result={}
    for f in set(pairs.values())-{'partner'}:
        shared=spans[f].keys() & spans['partner'].keys()
        passing={t for t in shared if any(min(b,d)-max(a,c)+1<=10 for a,b in spans[f][t] for c,d in spans['partner'][t])}
        result[f]=(len(queries[f]),len(spans[f]),len(long[f]),len(shared),len(passing))
    print('partner queries, targets',len(queries['partner']),len(spans['partner']))
    print('total candidate queries, unique targets, long targets',sum(r[0] for r in result.values()),len(set().union(*(spans[f] for f in result))),len(set().union(*(long[f] for f in result))))
    return result
assert process('../probe.tsv',{'x':'x','y':'partner'},{'x':147,'y':614})=={'x':(1,2,1,1,1)}
assert Path('../query.tsv').stat().st_size>0
result=process('../query.tsv',{g:family[g] if g in candidates else 'partner' for g in candidates.union(partner)},{g:len(v) for g,v in seq.items()})
with open('composite.tsv','w') as stream:
    print('family','genes_with_hit','targets','long_targets','shared','disjoint',sep='\t',file=stream)
    for f in panel: print(f,*result[f],sep='\t',file=stream)
print('families with hits, long targets, shared, disjoint',*[sum(r[i]>0 for r in result.values()) for i in range(1,5)])
