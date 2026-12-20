from pathlib import Path
from collections import defaultdict, Counter
import csv, itertools

base = Path(__file__).resolve().parent
taxfile = base.parents[3]/'analysis/sorting_draft/inputs/taxonomy_r232.tsv'
ids = {'F33PRr1__single_SemiBin_10::F33PRr1_1456961_16':'R',
       'F27Dr1__single_SemiBin_111::F27Dr1_263647_7':'F',
       'V30PRr1__self_SemiBin_1464::V30PRr1_1521815_49':'M'}
windows = defaultdict(dict)
with (base.parent/'loci').open() as f:
    for row in csv.DictReader(f, delimiter='\t'):
        key = row['genome'],row['contig'],int(row['focal_index'])
        d = int(row['offset'])
        assert key[2]+d == int(row['index']) and d not in windows[key]
        if d == 0:
            assert row['family']==row['focal_family']
        windows[key][d] = ids.get(row['family'],'X'),row['strand']
def read(w):
    direction = {'+':1,'-':-1}[w[0][1]]
    return {d*direction: a if b==w[0][1] else a.lower() for d,(a,b) in w.items()}
assert read({0:('M','-'),-1:('R','-'),-2:('F','+')})=={0:'M',1:'R',2:'f'}
assert read({0:('M','+'),1:('R','+'),2:('F','+')})=={0:'M',1:'R',2:'F'}
copies=defaultdict(list)
calls=defaultdict(list)
reverse_check=[]
for (g,c,i),window in windows.items():
    w=read(window)
    copies[w[0]].append(g)
    if w[0]=='R':
        if w.get(1)=='F':
            calls['RF'].append(g)
            reverse_check.extend(g for j in (-1,2) if w.get(j)=='m')
            if -1 not in w or 2 not in w:
                calls['missing'].append(g)
        if w.get(-1)=='F':
            calls['FR'].append(g)
    if w[0]=='M':
        for start in [-2,-1,0]:
            word=''.join(w.get(j,'.') for j in range(start,start+3))
            if set(word.upper())==set('MRF'):
                calls[word].append(g)
for label,values in copies.items():
    print(label,len(values),len(set(values)))
print('shared RF',len(set(copies['R'])&set(copies['F'])))
assert (len(calls['RF']),len(set(calls['RF'])),len(calls['FR']))==(252,251,16)
with taxfile.open() as f:
    taxa={r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in csv.DictReader(f,delimiter='\t')}
def show(k,values):
    gs=set(values)
    orders=Counter(taxa[g][3] for g in gs if taxa[g][3][3:])
    genera={taxa[g][5] for g in gs if taxa[g][5][3:]}
    print(k,len(values),len(gs),len(orders),len(genera))
    if k=='primary': print(orders)
for p in itertools.permutations('MRF'):
    calls[''.join(p)]
for k,v in sorted(calls.items()):
    show(k,v)
primary=calls['MRF']+calls['RFM']
# The opposite strand reads RF in reverse order in the M-centred window.
opposite=calls['Mfr']+calls['frM']
assert Counter(opposite)==Counter(reverse_check)
allorders=sum((calls[''.join(p)] for p in itertools.permutations('MRF')),[])
assert set(primary+opposite)<=set(calls['RF'])
show('primary',primary)
show('opposite',opposite)
show('all',allorders)
show('upper',list(set(primary+calls['missing'])))
