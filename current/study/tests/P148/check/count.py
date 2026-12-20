import gzip,csv,re
from pathlib import Path
from collections import Counter
base=Path(__file__).resolve().parents[4]/'analysis'
inputs=base/'sorting_draft/inputs'
def rows(f):
    with gzip.open(f,'rt') as s:
        for line in s: yield line.rstrip('\n').split('\t')
with gzip.open(base/'revision/biology/results/all_marker_calls.tsv.gz','rt') as s:
    calls=list(csv.DictReader(s,delimiter='\t'))
screens=['original','same_batch']
def groups(pattern):
    return [{r['family']:r['pfam'] for r in calls if r['analysis']==sc and r['habitat']=='root-adjacent' and re.search(pattern,r['pfam']+' | '+r['desc'])} for sc in screens]
a,b=groups('HTH_18|AraC')
x,y=groups('ACR_tran|MMPL|HlyD|OEP')
targets=a.keys()&b.keys()
partners=x.keys()&y.keys()
for f in [x,y,partners]:
    print(len(f),Counter((x|y)[k] for k in f))
print('AraC',len(a),len(b),len(targets),[a[i] for i in sorted(targets)])
def eligible(i,j,key,key2,length,length2,n,m):
    return i!=j and key==key2 and 10*abs(length-length2)<=length and n<=2*m and m<=2*n
assert not eligible(1,1,'X','X',100,100,10,10)
assert not eligible(1,2,'X','Y',100,100,10,10)
assert not eligible(1,2,'X','X',100,111,10,10)
assert eligible(1,2,'X','X',100,110,10,20)
keys={r['family']:(r['cog'],r['ko'],r['pfam']) for r in calls}
profiles={keys[k] for k in targets}
cand={}
for r in rows(inputs/'og_annot.tsv.gz'):
    k=r[0]
    key=tuple(r[3:6])
    if k in targets|partners: assert key==keys[k],(k,key,keys[k])
    if key in profiles and k not in a and k not in b: cand[k]=key
wanted=cand.keys()|targets|partners
gen={r[0]:set(r[2].split(',')) for r in rows(inputs/'og_by_species.tsv.gz') if r[0] in wanted}
for r in calls:
    if r['family'] in wanted: assert int(r['catalogue_species'])==len(gen[r['family']])
length={r[0]:float(r[4]) for r in rows(inputs/'og_composition.tsv.gz') if r[0] in wanted}
order={r[0]:r[3].split(';')[3][3:] for r in list(csv.reader(open(inputs/'taxonomy_r232.tsv'),delimiter='\t'))[1:]}
def stat(g):return len(g),len({order[i] for i in g}-{''})
paired=set()
for k in sorted(targets):
    matches=[j for j in cand if j in length and j in gen and eligible(k,j,keys[k],cand[j],length[k],length[j],len(gen[k]),len(gen[j]))]
    g=gen[k].intersection(set().union(*(gen[j] for j in matches)))
    paired.update(g)
    print(keys[k],length[k],len(gen[k]),len(matches),stat(g))
allg=set().union(*(gen[k] for k in targets))
for subset in [allg,paired]:
    print('total',stat(subset))
    for include in [False,True]:
        p=set().union(*(gen[k] for k in partners if include or x[k]!='OEP'))
        print('include channel',include,stat(subset&p))
print('individual',[(a[i],len(gen[i]),len(gen[i]&p)) for i in sorted(targets)])
