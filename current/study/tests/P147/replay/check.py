"""Run python3 tests/P147/replay/check.py from project root."""
from pathlib import Path
import collections,csv,gzip,itertools,sys
out=Path(__file__).resolve().parent
tests=out.parents[1]
def distance(a,b,x,y):
    if a is b:
        return min(row.index(y,row.index(x)) - row.index(x) for rev in (a,a[::-1]) for row in [rev+rev])
    return min((u+v).index(y)-u.index(x) for u,v in itertools.product((a,a[::-1]),(b,b[::-1])))
assert distance('00x00','00y00','x','y')==5
assert distance('000x000','00y00','x','y')==6
assert distance('x00000','000000y','x','y')==1
toy='0x00000000y00'
assert distance(toy,toy,'x','y')==4
print(sys.version,'toy checks passed')
with open(tests/'P040/windows') as f: family=next(csv.DictReader(f,delimiter='\t'))['focal_family']
with open(tests/'P041/counts.tsv') as f: ref={r['genome']:r for r in csv.DictReader(f,delimiter='\t')}
bins=collections.defaultdict(lambda: collections.defaultdict(list))
with gzip.open(tests/'P041/bins.gz','rt') as f:
    for line in f:
        fields=line.split('\t')
        ko=fields[13].split(',')
        c='ko:K06720' in ko
        bins[fields[0]][fields[1]].append((int(fields[3]), c and fields[7]==family,c,'ko:K10674' in ko))
assert set(ref)==set(bins)
miss={}
n=0
for g,cts in sorted(bins.items()):
    markers=[]; others=[]; ds=[]
    for a in cts.values():
        a.sort()
        for i,x in enumerate(a):
            if any(x[1:]):
                assert sum(r[0]==x[0] for r in a)==1
                assert not (x[2] and x[3])
                if x[1]:markers.append((a,x))
                if x[2]:others.append((a,x))
                if x[3]:ds.append((a,x))
    r=ref[g]
    assert (len(markers),len(ds))==(int(r['c']),int(r['d']))
    if not markers or not ds:continue
    n+=1
    direct=sum(a is b and abs(a.index(x)-a.index(y))<=5 for a,x in markers for b,y in ds)
    assert direct==int(r['local'])
    if direct:continue
    full=all(a.index(x)>=5 and a[::-1].index(x)>=5 for a,x in markers)
    assert int(full)==int(r['full'])
    def best(cs):return min(distance(a,b,x,y) for a,x in cs for b,y in ds)
    miss[g]=best(markers),best(others),int(full),int(r['pass90']),r['order']
print(n,len(miss),sum(x[2] for x in miss.values()))
with open(out/'replay.tsv','w') as f:
    print('genome','minimum','any','full','pass90','order',sep='\t',file=f)
    for g,x in miss.items():print(g,*x,sep='\t',file=f)
for j in [0,1]:
    def rate(rows):return sum(x[j]>5 for x in rows),len(rows)
    print(j,rate(list(miss.values())),rate([x for x in miss.values() if x[3]]))
    omit=[(*rate([x for x in miss.values() if x[4]!=t]),t) for t in {x[4] for x in miss.values()}]
    print(sorted(omit,key=lambda x:x[0]/x[1])[::len(omit)-1])
    print(collections.Counter((x[2],x[j]>5) for x in miss.values()))
