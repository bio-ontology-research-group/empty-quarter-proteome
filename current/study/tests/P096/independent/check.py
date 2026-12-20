import csv, gzip, collections, sys
from pathlib import Path
print(sys.version)
src = Path('../../../../analysis/sorting_draft/inputs')
with (src/'taxonomy_r232.tsv').open() as fh:
    tx = {r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in csv.DictReader(fh,delimiter='\t')}
focal = 'V45PRr1__self_SemiBin_488::V45PRr1_161295_16'
copies = collections.defaultdict(list)
coords = {}
with gzip.open('../../P058/window.gz','rt') as fh:
    for line in fh:
        row=line.rstrip('\n').split('\t')
        g,c,n = row[:3]
        key=(g,c,int(n))
        assert key not in coords
        coords[key]=row
        if row[7]==focal:
            copies[g].append(key)
print('focal', sum(map(len,copies.values())), 'genomes',len(copies))
assert (sum(map(len,copies.values())),len(copies))==(1137,1065)
excluded=set((src/'excl_pass90.txt').read_text().split())
named_species=collections.Counter(tx[g][6] for g in copies if tx[g][6]!='s__')
def classify(key,d):
    g,c,n=key
    r=d[key]
    strand=r[5]
    assert strand in ['+','-']
    nxt=d.get((g,c,n+int(strand+'1')))
    hit=bool(nxt and nxt[14]=='Usp' and nxt[5]==strand)
    complete=all((g,c,k) in d for k in range(n-2,n+3))
    neg=bool(nxt and nxt[14] not in ('','-') and 'Usp' not in nxt[14])
    return hit, complete, neg
def pilot():
    k=('a','b',3)
    d={('a','b',i):['']*5+['-']+['']*8+['Usp' if i==2 else 'X'] for i in range(1,6)}
    assert classify(k,d)==(True,True,False)
    d['a','b',2][5]='+'
    assert classify(k,d)==(False,True,False)
    d.pop(('a','b',5))
    d[k][5]='+'
    assert classify(k,d)==(False,False,True)
def mixed(v):
    return bool(v[0] and v[1] and len(v[0]|v[1])>1)
pilot()
assert not mixed(({'a','b'},set())) and not mixed(({'a'},{'a'})) and mixed(({'a'},{'b'}))
broad=collections.defaultdict(lambda:[set(),set()])
strict=collections.defaultdict(lambda:[set(),set()])
hits=0
with open('eligible.tsv','w') as f:
    print('genome','family','genus','hit',sep='\t',file=f)
    for g,keys in copies.items():
        fam,gen,sp=tx[g][4:7]
        for k in keys:
            hit,complete,neg=classify(k,coords)
            hits+=hit
            if gen=='g__': continue
            broad[gen][hit].add(g)
            if len(keys)>1 or not complete or fam=='f__' or g in excluded or named_species[sp]>1: continue
            if coords[k][11]!='COG0659' or coords[k][14]!='STAS,Sulfate_transp' or not (hit or neg):continue
            print(g,fam,gen,int(hit),sep='\t',file=f)
            strict[gen][hit].add(g)
print('same strand',hits)
assert hits==321
for label,table in [('ceiling',broad),('eligible',strict)]:
    both={gen for gen,v in table.items() if mixed(v)}
    families={tx[g][4] for gen in both for g in set.union(*table[gen])}
    print(label,'genera',len(table),'nonhit, hit counts',[sum(len(v[i]) for v in table.values()) for i in [0,1]],'mixed',len(both),'families',len(families))
    print(sorted(both))

with (src/'mag_index.tsv').open() as fh:
    tier={r['mag_id']:r['quality_tier'] for r in csv.DictReader(fh,delimiter='\t')}
quality={gen for gen,(left,right) in strict.items() if {tier[g] for g in left}&{tier[g] for g in right}}
print('same tier ceiling',len(quality),sorted(quality))
