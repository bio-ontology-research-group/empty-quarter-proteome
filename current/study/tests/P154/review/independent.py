from pathlib import Path
import re,csv,random
kd=dict(zip('IVLFCMAGTSWYPHEDNQKR',[45,42,38,28,25,19,18,-4,-7,-8,-9,-13,-16,-32,-35,-35,-35,-35,-39,-45]))
def score(s):
    v=list(map(kd.__getitem__,s))
    return max(sum(v[i:i+19]) for i in range(len(s)-18))
def detected(s):
    return score(s)>=304
assert detected('D'*25+'L'*19+'D'*25) and not detected('D'*25+'LD'*19+'D'*6)
base=Path('../../../literature/P122')
bad=set((base/'blacklist').read_text().splitlines())
for source in ['alpha','signalp']:
    f=iter((base/(source+'.fasta')).read_text().splitlines())
    hits=[]
    for h,s,a in zip(f,f,f):
        if h in bad or not 60<=len(s)<=130 or set(s)-kd.keys(): continue
        if source=='alpha':
            if len(re.findall('H+|h+',a))!=1: continue
        elif '|NO_SP|' not in h: continue
        hits.append(detected(s))
    print(source,sum(hits),len(hits))
    assert len(hits)>=20 and (sum(hits)/len(hits)>=.4 if source=='alpha' else sum(hits)/len(hits)<=.15)
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
seq={}
raw=Path('../../P019/raw.fa').read_text().split('>')[1:]
for entry in raw:
    h,*lines=entry.splitlines()
    s=''.join(lines)
    if 'partial=00' in h and not set(s)-kd.keys():
        assert h.split()[0] not in seq
        seq[h.split()[0]]=s
orders={}
for g in sorted(seq):
    o=tax[g.split('::')[0]]
    if o!='o__': orders.setdefault(o,g)
print('raw, complete, distinct, positive, best',len(raw),len(seq),len(set(seq.values())),sum(map(detected,seq.values())),max(map(score,seq.values()))/190)
print('orders, positive',len(orders),sum(detected(seq[g]) for g in orders.values()))
for o,g in sorted(orders.items()): print(o,g)
rng=random.Random(154)
print('shuffled',sum(detected(rng.sample(seq[g],len(seq[g]))) for g in orders.values() for _ in range(1000)),len(orders)*1000)
