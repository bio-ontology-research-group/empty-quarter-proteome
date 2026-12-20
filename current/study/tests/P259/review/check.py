from pathlib import Path
import gzip,csv,statistics
from collections import Counter, defaultdict
base=Path('../../../../analysis')
inp=base/'sorting_draft/inputs'
raw=base/'revision/order/raw'
def read(p):
    with open(p) as fh:
        yield from csv.DictReader(fh,delimiter='\t')
focal='F31Dr2__self_SemiBin_169::F31Dr2_574798_2'
m,l,target=Path('../../P028/panel').read_text().split()
prior={r['upstream']:r['gene'] for r in read('../../P258/calls.tsv') if r['family']==focal and r['group']=='rows' and r['pair']=='1'}
def nextgene(g,d):
    stem,num=g.rsplit('_',1)
    return stem+'_'+str(int(num)+d)
def score(d,f,s):
    return f==target and d==s
pilots=set()
for r in read('../../P254/rows.tsv'):
    g=r['upstream']
    if g in prior:
        d=int(r['orientation'])
        assert nextgene(g,d)==prior[g] and score(d,target,int(r['strand']))
        assert not score(d,target,-d) and not score(d,m,d)
        pilots.add(d)
assert pilots=={-1,1} and len(prior)==54
vk=set()
sp=set()
for line in gzip.open(inp/'og_annot.tsv.gz','rt'):
    a=line.strip().split('\t')
    if 'VKOR' in a[5].split(','):vk.add(a[0])
    if 'SPW' in a[5].split(','):sp.add(a[0])
assert target in sp and focal in vk
controls=vk-{focal,m,l,target}
def genome(g):return g.split('::')[0]
def stream():
    signs=gzip.open(raw/'strand.gz','rb').read()
    assert set(signs)=={45,49}
    with gzip.open(raw/'cluster.gz','rb') as lines:
        for i,line in enumerate(lines):
            if line.startswith(focal.encode()+b'\t') or line.partition(b'\t')[0] in cb:
                f,g=line.decode().split()
                yield f,g,1 if signs[i]==49 else -1
    assert i+1==len(signs)
    print('total',i+1)
cb={s.encode() for s in controls}
copies={}
alt=set()
sizes=Counter()
choices=defaultdict(set)
for f,g,d in stream():
    sizes[f]+=1
    if f!=focal:choices[genome(g)].add(f)
    if f==focal:
        assert g not in copies
        copies[g]=d
    else:alt.add(genome(g))
print('copies',len(copies),flush=True)
wanted={nextgene(g,d).encode() for g,d in copies.items()}
found={}
with gzip.open(raw/'cluster.gz','rb') as lines:
    signs=gzip.open(raw/'strand.gz','rb').read()
    for i,line in enumerate(lines):
        f,_,g=line.rstrip().partition(b'\t')
        if g in wanted:
            assert g.decode() not in found
            found[g.decode()]=(f.decode(),1 if signs[i]==49 else -1)
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3][3:] for r in read(inp/'taxonomy_r232.tsv')}
comp={r['mag']:float(r['completeness']) for r in read(inp/'genome_traits.tsv')}
bad=set((inp/'excluded_genomes.txt').read_text().split())
n=Counter(map(genome,copies))
known={tax[genome(g)] for g in prior}
print('known',len(known))
counts=Counter()
data=[]
assert prior.keys()<=copies.keys()
for g,d in copies.items():
    a=genome(g)
    o=tax[a]
    j=nextgene(g,d)
    f,s=found.get(j,(None,None))
    k='excluded' if a in bad else 'unnamed' if not o else 'multi' if n[a]>1 else 'eligible'
    counts[k]+=1
    if g in prior:assert prior[g]==j and score(d,f,s) and k=='eligible'
    if k=='eligible':
        status='hit' if score(d,f,s) else 'missing' if not f else 'opposite' if d!=s else 'otherSPW' if f in sp else 'other'
        data.append((o,status,a,comp[a]))
print('by copy',counts,'genomes',len(n))
print('new orders',len({o for o,t,a,c in data}-known),'with controls',sorted({o for o,t,a,c in data if a in alt}-known))
cm={r["genome"]:float(r["checkm_completeness"]) for r in read(inp/"taxonomy_r232.tsv")}
for cutoff in [0,90,"taxonomy"]:
    by=defaultdict(list)
    for o,t,a,c in data:
        if (cm[a]>=90 if cutoff=="taxonomy" else c>=cutoff):by[o].append(t)
    print(cutoff,Counter(t for group in by.values() for t in group))
    for positive in [{'hit'},{'hit','missing'}]:
        r=[sum(t in positive for t in group)/len(group) for group in by.values()]
        drops=[statistics.mean(r[:i]+r[i+1:]) for i in range(len(r))]
        print(len(r),sum(x>0 for x in r),statistics.mean(r),min(drops),max(drops))
print('size gate',sorted({o for o,t,a,c in data if any(0.5<=sizes[f]/sizes[focal]<=2 for f in choices[a])}-known))
cm={r['genome']:float(r['checkm_completeness']) for r in read(inp/'taxonomy_r232.tsv')}
print('discrepancies',[(a,c,cm[a]) for o,t,a,c in data if (c>=90)!=(cm[a]>=90)])
