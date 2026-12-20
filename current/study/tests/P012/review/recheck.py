"""From project root run python3 tests/P012/review/recheck.py"""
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
targets={line.split()[1] for line in open('tests/P008/ng.tsv')}
ids=[]
for path in sorted((base/'raw/mags').glob('*.faa')):
    for line in path.open():
        if line.startswith('>'):
            pid,x,y,*_=line[1:].split(' # ')
            ids.append((pid,int(x)-1,int(y)))
assert targets<=set(p for p,_,_ in ids)
for i,(row,(p,x,y)) in enumerate(zip(rows('raw/cds.tsv'),ids,strict=True)):
    assert (row['ct'],int(row['start']),int(row['end']))==(p.rsplit('_',1)[0],x,y)
pairs=np.loadtxt(base/'results/matches.tsv',dtype=int)
assert pairs.shape[1]==6 and pairs.min()>=0 and pairs.max()<len(ids)
hits=np.array([p in targets for p,_,_ in ids])[pairs]
keep=~hits.any(axis=1)
genomes=np.array([p.split(':')[0] for p,_,_ in ids])[pairs]
assert (genomes==genomes[:,0,None]).all()
counts=defaultdict(lambda:np.zeros(pairs.shape,dtype=np.int64))
for row in rows('results/library.tsv'):
    y=np.load(base/'raw/rna'/(row['run_accession']+'.npy'))
    assert y.shape==(len(ids),) and y.sum()==int(row['mapped'])
    counts[float(row['time']),row['rep']]+=y[pairs]
def evaluate(mask,phase,reps):
    table=defaultdict(lambda:np.zeros(4))
    def pool(times):
        return sum(counts[t,r] for t in times for r in reps)[mask]
    for g,v,w in zip(genomes[mask,0],pool([phase]),pool([3,6,12])):
        table[g]+=np.array([v[0],v[1:].mean(),w[0],w[1:].mean()])
    return ratio(table.values())
for ref in rows('results/rna.tsv'):
    if ref['subset']=='all' and ref['phase'] in ['dry','late']:
        assert abs(evaluate(slice(None),0 if ref['phase']=='dry' else 55,ref['rep'])-float(ref['OR']))<1e-6
print('targets',len(targets),'all sets',len(pairs),'retained',keep.sum(),'genomes',len(set(genomes[keep,0])))
print('candidate hit, any control hit',Counter(zip(hits[:,0].tolist(),hits[:,1:].any(axis=1).tolist())))
print('distinct hit candidates and controls',*[len(set(j[m])) for j,m in [(pairs[:,0],hits[:,0]),(pairs[:,1:],hits[:,1:])]])
assert keep.sum()>=1800 and len(set(genomes[keep,0]))>=80
for rep in ['CEF','C','E','F']:
    for phase in (0,55):
        print(rep,phase,'all',evaluate(slice(None),phase,rep),'retained',evaluate(keep,phase,rep))
