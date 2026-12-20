"""From project root run python3 tests/P013/review/recheck.py"""
import csv
from pathlib import Path
from collections import defaultdict, Counter
import numpy as np
base=Path('../analysis/revision/discovery')
def rows(name):
    with open(base/name) as f:
        yield from csv.DictReader(f, delimiter='\t')
def ratio(tables):
    top=bottom=0
    for a,b,c,d in tables:
        n=a+b+c+d
        if n:
            top+=a*d/n
            bottom+=b*c/n
    return top/bottom
assert ratio([(2,1,1,1)])==2 and ratio([(6,2,3,1),(3,6,2,4)])==1
import re
from Bio.SeqIO.FastaIO import SimpleFastaParser
study=Path('tests/P013')
queries={int(i):s for i,s in SimpleFastaParser(open(study/'both.fa'))}
ids=[]
for path in sorted((base/'raw/mags').glob('*.faa')):
    with path.open() as f:
        for header,seq in SimpleFastaParser(f):
            pid,x,y,*_=header.split(' # ')
            if len(ids) in queries:
                assert queries[len(ids)]==seq.rstrip('*')
            ids.append((pid,int(x)-1,int(y)))
for i,(row,(p,x,y)) in enumerate(zip(rows('raw/cds.tsv'),ids,strict=True)):
    assert (row['ct'],int(row['start']),int(row['end']))==(p.rsplit('_',1)[0],x,y)
pairs=np.loadtxt(base/'results/matches.tsv',dtype=int)
assert pairs.shape[1]==6 and pairs.min()>=0 and pairs.max()<len(ids)
assert set(pairs.ravel())==queries.keys()
def label(t):
    return bool(re.search(r'\b[35]0S ribosomal protein [ub]?[LS]\d+',t,re.I)) and not re.search(r'ase\b|assembly|modif',t,re.I)
assert label('50S ribosomal protein bL34') and label('30S ribosomal protein S7')
assert not label('50S ribosomal protein L3 methyltransferase')
targets=set()
seen=set()
for fields in csv.reader(open(study/'hits.tsv'),delimiter='\t'):
    i=int(fields[0])
    assert i in queries and i not in seen and len(queries[i])==int(fields[4]) and float(fields[5])<=1e-4
    seen.add(i)
    if label(fields[6]):
        targets.add(i)
assert targets
hits=np.isin(pairs,list(targets))
keep=~hits[:,1:].any(axis=1)
genomes=np.array([p.split(':')[0] for p,_,_ in ids])[pairs]
assert (genomes==genomes[:,0,None]).all()
counts=defaultdict(lambda:np.zeros(pairs.shape,dtype=np.int64))
for row in rows('results/library.tsv'):
    y=np.load(base/'raw/rna'/(row['run_accession']+'.npy'))
    assert y.shape==(len(ids),) and y.sum()==int(row['mapped'])
    counts[float(row['time']),row['rep']]+=y[pairs]
assert all((t,r) in counts for t in (0,3,6,12,55) for r in "CEF")
def evaluate(mask,phase,reps):
    table=defaultdict(lambda:np.zeros(4))
    def pool(times):
        return sum(counts[t,r] for t in times for r in reps)[mask]
    for g,v,w in zip(genomes[mask,0],pool([phase]),pool([3,6,12])):
        table[g]+=np.array([v[0],v[1:].mean(),w[0],w[1:].mean()])
    if reps=='CEF' and mask is keep:
        a,b,c,d=np.array([table[g] for g in sorted(table)]).T
        n=a+b+c+d
        t=a*d/np.maximum(n,1)
        u=b*c/np.maximum(n,1)
        sample=np.random.default_rng(13013).integers(0,len(n),(10000,len(n)))
        estimates=t[sample].sum(1)/u[sample].sum(1)
        loo=(t.sum()-t)/(u.sum()-u)
        print('retained',phase,'interval',np.quantile(estimates,[.00625,.99375]),'leave-one range',loo.min(),loo.max(),'nonzero strata',(n>0).sum())
    return ratio(table.values())
for ref in rows('results/rna.tsv'):
    if ref['subset']=='all' and ref['phase'] in ['dry','late']:
        assert abs(evaluate(slice(None),0 if ref['phase']=='dry' else 55,ref['rep'])-float(ref['OR']))<1e-6
print('query count and annotated',len(queries),len(seen))
print('targets',len(targets),'all sets',len(pairs),'retained',keep.sum(),'genomes',len(set(genomes[keep,0])))
print('candidate hit, any control hit',Counter(zip(hits[:,0].tolist(),hits[:,1:].any(axis=1).tolist())))
print('distinct hit candidates and controls',*[len(set(j[m])) for j,m in [(pairs[:,0],hits[:,0]),(pairs[:,1:],hits[:,1:])]])
assert keep.sum()>=1800 and len(set(genomes[keep,0]))>=80
for rep in ['CEF','C','E','F']:
    for phase in (0,55):
        print(rep,phase,'all',evaluate(slice(None),phase,rep),'retained',evaluate(keep,phase,rep))
controls=sorted(set(pairs[:,1:].ravel()))
bygenome=defaultdict(set)
for i in controls:
    bygenome[ids[i][0].split(':')[0]].add(i)
both={g:(s&targets,s-targets) for g,s in bygenome.items() if s&targets and s-targets}
gc={i:float(r['gc']) for i,r in enumerate(rows('raw/cds.tsv')) if i in queries}
def charge(seq):
    return (seq.count('K')+seq.count('R')-seq.count('D')-seq.count('E'))/len(seq)
def cost(i,j):
    a,b=queries[i],queries[j]
    gaps=[abs(len(a)-len(b))/(.25*len(a)),abs(gc[i]-gc[j])/.05,abs(charge(a)-charge(b))/.05]
    return sum(gaps) if max(gaps)<=1 else float('inf')
adjusted={}
for g,(s,v) in both.items():
    pool=set(v)
    for i in sorted(s):
        gap,j=min(((cost(i,j),j) for j in pool),default=(float('inf'),None))
        if np.isfinite(gap):
            u,w=adjusted.setdefault(g,(set(),set()))
            u.add(i)
            w.add(j)
            pool.remove(j)
index={i:k for k,i in enumerate(pairs.ravel())}
for name,groups in [('unique',both),('matched',adjusted)]:
    print(name,len(groups),'genomes',sum(len(u) for u,v in groups.values()),'labelled')
    if len(groups)<20: continue
    for phase in (0,55):
        def total(times):
            return sum(counts[t,r].ravel() for t in times for r in 'CEF')
        middle,dry=total([3,6,12]),total([phase])
        tables=[[sum(y[index[i]] for i in z) for y in (middle,dry) for z in groups[g]] for g in sorted(groups)]
        a,b,c,d=np.array(tables).T.astype(float)
        n=np.maximum(1,a+b+c+d)
        sample=np.random.default_rng(13013).integers(0,len(n),(10000,len(n)))
        estimates=(a*d/n)[sample].sum(1)/(b*c/n)[sample].sum(1)
        print(name,phase,ratio(tables),np.quantile(estimates,[.00625,.99375]))
