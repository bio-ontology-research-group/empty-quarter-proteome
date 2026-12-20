import gzip,csv,itertools
from collections import defaultdict, Counter
from pathlib import Path
src=Path('../../../../analysis/sorting_draft')
def rows(stream):
    return csv.DictReader(stream,delimiter='\t',quoting=csv.QUOTE_NONE)
with open(src/'inputs/taxonomy_r232.tsv') as f:
    tax={x['genome']: x['canonical_gtdb_r232_classification'].split(';')[3].removeprefix('o__') for x in rows(f)}
families={'F27Dr1__single_SemiBin_111::F27Dr1_263647_7':'O','F33PRr1__single_SemiBin_10::F33PRr1_1456961_16':'R'}
def relation(r,o):
    a,i,s=r
    b,j,t=o
    if a!=b:return 'distinct'
    if abs(i-j)>1:return 'spaced'
    assert i!=j
    if s!=t:return 'opposite'
    return 'RO' if (i<j)==(s=='+') else 'OR'
assert relation(('c',4,'-'),('c',3,'-'))=='RO'
assert relation(('c',4,'+'),('c',3,'+'))=='OR'
assert relation(('c',4,'-'),('c',3,'+'))=='opposite'
assert relation(('c',4,'-'),('b',3,'-'))=='distinct'
def load():
    with gzip.open(src/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
        line=next(f)
        yield from rows(itertools.chain([line],(l for l in f if l.partition('\t')[0] in families)))
data=defaultdict(list)
for key,group in itertools.groupby(load(),lambda x:(x['focal_family'],x['genome'],x['contig'],int(x['focal_index']))):
    fam,g,contig,j=key
    window={int(x['index'])-j:x for x in group}
    assert window[0]['family']==fam
    strand=window[0]['strand']
    assert strand in ('-','+')
    label=families[fam]
    offset=1 if (strand=='+')==(label=='R') else -1
    data[g,label].append(((contig,j,strand),offset in window))
R={g for g,f in data if f=='R'}
O={g for g,f in data if f=='O'}
orders=sorted(set(tax[g] for g in R)-{''})
print(len(R),len(O),len(R&O),len(orders))
counts={order:Counter() for order in orders}
diag=Counter()
seen=set()
for g in sorted(R&O):
    r,o=data[g,'R'],data[g,'O']
    if len(r)==len(o)==1 and r[0][1] and o[0][1] and tax[g]:
        a,b=r[0][0],o[0][0]
        kind=relation(a,b)
        if kind not in seen: print('example',g,a,b,kind);seen.add(kind)
        counts[tax[g]][kind=='RO']+=1
print('observed',sum(counts.values(),Counter()))
status=[]
for half in (0,1):
    hits={q:(counts[q][True],counts[q][False]) for q in orders[half::2] if min(counts[q][b] for b in (True,False))>=3}
    print('half',half,hits)
    status.append(len(hits))
if min(status)<4:
    print('Stop. Diagnostic by priority RO > OR > opposite > spaced > distinct')
    for g in sorted(R&O):
        r,o=data[g,'R'],data[g,'O']
        kinds={relation(i,j) for (i,_),(j,_) in itertools.product(r,o)}
        group='single' if len(r)==len(o)==1 else 'multi'
        best=next(k for k in ['RO','OR','opposite','spaced','distinct'] if k in kinds)
        diag[group,best]+=1
    print(diag)
