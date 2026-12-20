from collections import defaultdict, Counter
from pathlib import Path
from statistics import mean
from itertools import combinations
import csv, gzip, subprocess, json

here = Path(__file__).resolve().parent
tests = here.parents[1]
aa = set("ACDEFGHIKLMNPQRSTVWY")

def compare(a,b,c,d):
    sites = [x for x in zip(a,b,c,d) if aa.issuperset(x)]
    n = len(sites)
    if n < 200:
        return None
    observed = sum((x==u)+(y==v)-(x==v)-(y==u) for x,y,u,v in sites)
    p,q,r,s = map(Counter,zip(*sites))
    expected = sum((p[k]-q[k])*(r[k]-s[k]) for k in aa)
    return n, 50*observed/n, 50*(observed*n-expected)/(n*n)

A,C = 'AC'*150, 'CA'*150
assert compare(A,A,A,A)==(300,0,0)
assert compare(A,C,A,C)==(300,100,100)
assert compare('A'*200,'C'*200,'A'*200,'C'*200)==(200,100,0)
assert compare(A,C,A,'-'*101+C[101:]) is None

def rows(path):
    with (tests/path).open() as f:
        yield from csv.DictReader(f,delimiter='\t')

meta={r['genome']:(r['order'],r['quality']=='True') for r in rows('P087/results.tsv')}
near={r['gene'] for r in rows('P086/windows.tsv') if abs(int(r['offset']))<=2 and r['ko']=='ko:K05343'}
seq={}
for rec in gzip.open(tests/'P088/seq/members.gz','rt').read().split('>')[1:]:
    header,*body=rec.splitlines()
    assert 'partial=00' in header
    seq[header.split()[0]]=''.join(body)
assert len(seq)==93
hits=defaultdict(list)
for row in (tests/'P088/independent.dom').read_text().splitlines():
    if row.startswith('#'): continue
    f=row.split()
    assert len(seq[f[3]])==int(f[5])
    hits[f[3]].append((f[0],int(f[17]),int(f[18])))
pairs={}
for gene,domains in hits.items():
    if gene in near: continue
    if not any(t=='Alpha-amylase' and end<start for t,_,end in domains for name,start,_ in domains if name in ('APH','Mak_N_cap')): continue
    genome=gene.split('::')[0]
    short,=[g for g in near & seq.keys() if g.startswith(genome+'::')]
    assert genome not in pairs and len(seq[short])<len(seq[gene])
    pairs[genome]=(short,gene)
orders=sorted({meta[g][0] for g in pairs})
print(len(pairs),orders,sum(meta[g][1] for g in pairs))
assert len(pairs)==21 and len(orders)==10 and sum(meta[g][1] for g in pairs)==14
model=here/'model.hmm'
model.write_bytes(gzip.open(tests.parent/'literature/P088/PF00128.gz').read())
assert 'PF00128.32' in model.read_text()

def align(subset):
    fasta=''.join(f'>{g}\n{seq[g][:480]}\n' for k in pairs if meta[k][0] in subset for g in pairs[k])
    output=subprocess.check_output(['hmmalign','--outformat','A2M',str(model),'-'],input=fasta,text=True)
    for rec in output.split('>')[1:]:
        header,*body=rec.splitlines()
        matches=''.join(x for x in ''.join(body) if x.isupper() or x=='-')
        assert len(matches)==449
        aligned[header.split()[0]]=matches[:300]

def report(label,subset,quality=False):
    data=defaultdict(list)
    used=set()
    for g,h in combinations(sorted(pairs),2):
        a,b=sorted((meta[g][0],meta[h][0]))
        if a==b or a not in subset or b not in subset: continue
        if quality and not (meta[g][1] and meta[h][1]): continue
        value=compare(*(aligned[x] for x in pairs[g]+pairs[h]))
        if value:
            data[a,b].append(value)
            used.update([g,h])
    raw={k:mean(x[1] for x in v) for k,v in data.items()}
    corrected=mean(mean(x[2] for x in v) for v in data.values())
    result=dict(genomes=len(used),orders=len({meta[g][0] for g in used}),comparisons=sum(map(len,data.values())),
        order_pairs=len(data),positive=sum(v>0 for v in raw.values()),pp=mean(raw.values()),adjusted_pp=corrected,
        min_sites=min(x[0] for v in data.values() for x in v))
    if label=='all':
        result['omissions']={o:mean(v for k,v in raw.items() if o not in k) for o in subset if any(o in k for k in raw)}
    print(label,result,flush=True)
    result['order_means_pp']={' '.join(k):v for k,v in raw.items()}
    (here/(label+'.json')).write_text(json.dumps(result,indent=2)+'\n')

aligned={}
align(orders[:-3])
report('training',orders[:-3])
align(orders[-3:])
report('holdout',orders[-3:])
report('all',orders)
report('quality',orders,True)
with (here/'pairs.tsv').open('w') as f:
    print('genome','order','quality','short','long','short_sites','long_sites',sep='\t',file=f)
    for g,(s,l) in sorted(pairs.items()):
        print(g,*meta[g],s,l,sum(c in aa for c in aligned[s]),sum(c in aa for c in aligned[l]),sep='\t',file=f)
