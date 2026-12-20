import csv,gzip,collections,math,statistics
from pathlib import Path
src=Path(__file__).resolve().parents[2]
panel=set((src/'P028/panel').read_text().splitlines())
pairs=collections.defaultdict(dict)
for r in csv.DictReader(open(src/'P027/calls.tsv'),delimiter='\t'):
    if r['primary']=='1':
        assert r['f'] not in pairs[r['g']]
        pairs[r['g']][r['f']]=r
pairs={g:d for g,d in pairs.items() if len(d)==2}
loci={}
with gzip.open(src.parents[1]/'analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt') as fi:
    next(fi)
    for line in fi:
        fam,g,c,i,off,j,a,b,s,gene,_,_,_,_,_,_,pf,_=line.rstrip('\n').split('\t')
        if g not in pairs or fam not in panel: continue
        key=g,c,int(j)
        val=int(a),int(b),s,gene,pf
        assert loci.setdefault(key,val)==val
bygene={v[3]:k for k,v in loci.items()}
out=collections.defaultdict(list)
records=[]
for g,d in pairs.items():
    scores=[]
    for f in ('M14','M30'):
        u=d[f]
        _,c,i=bygene[u['gene']]
        a,b,s,gene,pf=loci[g,c,i]
        assert s in '+-' and len(s)==1
        n=loci.get((g,c,i+(1 if s=='+' else -1)))
        if not n:
            scores.append(None)
            continue
        x,y,t,ng,np=n
        gap=x-b-1 if s=='+' else a-y-1
        scores.append(int(s==t and 'SPW' in np.split(',')))
        records.append([u['order'],g,f,gene,ng,gap,y-x+1,np,s,t,scores[-1]])
    out[u['order']].append(tuple(scores))
print(len(pairs),len(out),collections.Counter(sum(out.values(),[])))
diffs=[]
for order,z in sorted(out.items()):
    a=[x-y for x,y in z if None not in (x,y)]
    print(order,collections.Counter(z),statistics.mean(a) if a else '-')
    if a: diffs.append(statistics.mean(a))
n=sum(x!=0 for x in diffs)
k=sum(x>0 for x in diffs)
p=2*sum(math.comb(n,i) for i in range(min(k,n-k)+1))/2**n
print(statistics.mean(diffs),n,k,p,min((sum(diffs)-v)/(len(diffs)-1) for v in diffs),max((sum(diffs)-v)/(len(diffs)-1) for v in diffs))
print(collections.Counter((r[2],r[7]) for r in records if r[-1]))
print(len(records),len(set(r[4] for r in records)),len(set(r[4] for r in records)&set(r[3] for r in records)))
with open(Path(__file__).with_name('audit.tsv'),'w') as fo:
    w=csv.writer(fo,delimiter='\t')
    w.writerow('order genome family focal next gap length_nt pfam strand adjacent_strand hit'.split())
    w.writerows(records)
for f in ('M14','M30'):
    print(f,'focal SPW',sum('SPW' in loci[bygene[d[f]['gene']]][4].split(',') for d in pairs.values()))
