from pathlib import Path
import gzip,csv
from collections import Counter
p=Path('../analysis/sorting_draft/inputs')
a=Path('tests/P036')
def table(f):
    return csv.DictReader(open(f),delimiter='\t')
def pair(seq,sites):
    starts=[]
    for site in sites.split(','):
        j=int(site[:-5])-1
        assert seq[j:j+5]==site[-5:]
        starts.append(j)
    assert starts[0]<starts[1]
    return ''.join(seq[j+4] for j in starts)
assert pair('AAAAGAAAAE','1AAAAG,6AAAAE')=='GE'
assert pair('AAAAEAAAAD','1AAAAE,6AAAAD')=='ED'
labels=dict(zip((a/'ids').read_text().split(),['M32','M33']))
calls={r['id']:r for r in table(a/'calls.tsv') if r['rev']=='0'}
tax={r['genome']:r for r in table(p/'taxonomy_r232.tsv')}
def rank(b,k):
    return tax[b]['canonical_gtdb_r232_classification'].split(';')[k][3:]
raw={}
with gzip.open(a/'members.gz','rt') as f:
    for line in f:
        if line.startswith('>'):
            i=line[1:].split()[0]
            if ' ' not in line.strip():
                family=labels[i]
                continue
            assert i not in raw
            raw[i]=[family,'partial=00' in line,'']
        else:
            raw[i][2]+=line.strip()
assert raw.keys()==calls.keys()
rows=[]
for i,(l,full,s) in raw.items():
    b=i.split('::')[0]
    t=tax[b]
    q=float(t['checkm_completeness'])-5*float(t['contamination'])
    r=calls[i]
    s=s.rstrip('*')
    complete=full and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
    assert (l,rank(b,3),q,complete)==(r['label'],r['order'],float(r['quality']),int(r['complete']))
    x=pair(s,r['sites']) if r['mapped']=='1' else None
    if not rows: print('first',i,x)
    rows.append((l,b,i,complete,x,-q,int(r['pick'])))
members={}
with gzip.open(p/'og_by_species.tsv.gz','rt') as f:
    for line in f:
        k,_,v=line.rstrip().split('\t')
        if k in labels:
            l=labels[k]
            members[l]=set(v.split(','))
            assert members[l]=={b for lab,b,*_ in rows if lab==l}
            if len(members)==2: break
dual=members['M32']&members['M33']
excluded={rank(b,3) for b in dual}
outside={rank(b,3) for b in members['M33']}-excluded-{''}
copies=Counter(b for l,b,*_ in rows if l=='M33')
print(len(rows),len(dual),len(excluded-{''}),len(outside))
for drop in [set(),set((p/'excl_pass90.txt').read_text().split())]:
    picks={}
    for l,b,i,ok,x,nq,old in sorted(rows,key=lambda r:(r[5],r[2])):
        o=rank(b,3)
        if l=='M33' and b not in drop and o in outside and copies[b]==1 and ok and x:
            picks.setdefault(o,(rank(b,2),x,old))
    print(len(picks),Counter(x for c,x,h in picks.values()),sum(h for c,x,h in picks.values()))
    for c in sorted({c for c,x,h in picks.values()}):
        rest=[x for k,x,h in picks.values() if k!=c]
        print('omit',c,sum(x in ('GE','DE') for x in rest),len(rest))
