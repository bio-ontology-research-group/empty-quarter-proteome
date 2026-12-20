from pathlib import Path
import csv,gzip,subprocess
from collections import Counter, defaultdict
from statistics import mean
import os
os.chdir(Path(__file__).parent)
def rows(stream):
    return csv.DictReader(stream,delimiter='\t')
c = {r['gene']:r for r in rows(open('../../P027/calls.tsv')) if r['primary']=='1'}
gs = {r['g'] for r in c.values() if r['f']=='M14'} & {r['g'] for r in c.values() if r['f']=='M30'}
loci = defaultdict(dict)
for r in rows(gzip.open('../../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt')):
    if r['genome'] in gs:
        key = (r['genome'],r['contig'],int(r['index']))
        for k in ['gene','strand','pfam','start','end']:
            assert loci[key].setdefault(k,r[k])==r[k]
pairs = defaultdict(dict)
orders = {}
for (g,ct,i),a in list(loci.items()):
    if a['gene'] not in c: continue
    rec = c[a['gene']]
    assert orders.setdefault(g,rec['order'])==rec['order']
    for side in (-1,1):
        j=i+side if a['strand']=='+' else i-side
        b=loci[g,ct,j]
        gap=int(b['start'])-int(a['end'])-1 if j>i else int(a['start'])-int(b['end'])-1
        pairs[g][rec['f'],side]=(b['gene'],a['strand']==b['strand'],gap,b['pfam'])
assert all(len(pairs[g])==4 for g in gs)
genes=Counter(j for pair in pairs.values() for j,*_ in pair.values())
dual={r['genome'] for r in rows(open('../../P028/mapping.tsv')) if r['intact']=='CN'}
assert dual<=gs
print(len(gs),len(set(orders.values())),len(genes),genes.most_common(3),len(dual),Counter(orders[g] for g in dual),flush=True)
seq={}
ok=set()
for line in gzip.open('../members.gz','rt'):
    if line.startswith('>'):
        j,*fields=line[1:].split(' # ')
    elif j in genes:
        seq[j]=seq.get(j,'')+line.strip().rstrip('*')
        if 'partial=00' in fields[-1]: ok.add(j)
assert genes.keys()==seq.keys()
ok={j for j in ok if set(seq[j])<=set('ACDEFGHIKLMNPQRSTVWY')}
with open('verify.fa','w') as stream:
    for j,x in sorted(seq.items()):
        print('>'+j,x,'>reverse_'+j,x[::-1],sep='\n',file=stream)
subprocess.run(['hmmsearch','--cut_ga','--domtblout','verify.dom','../../P028/model','verify.fa'],stdout=subprocess.DEVNULL,check=True)
spans=Counter()
for line in open('verify.dom'):
    if line.startswith('#'): continue
    j,*rest=line.split()
    spans[j]=max(spans[j],int(rest[15])-int(rest[14])+1)
print('reverse', max(spans['reverse_'+j] for j in genes))
clean={g for g in gs if all(j in ok and gap>=0 for j,s,gap,p in pairs[g].values())}
def score(g,f,side,bound=False):
    j,s,gap,p=pairs[g][f,side]
    return int(s and (spans[j]>=70 or (bound and f=='M14' and side==-1 and (p=='-' or j not in ok))))
for group in [gs,dual,clean]:
    print('group',len(group),len({orders[g] for g in group}))
    for f in ['M14','M30']:
        print(f,Counter(tuple(score(g,f,d) for d in [-1,1]) for g in group))
        for d in [-1,1]:
            print(d,Counter((s,'SPW' in p.split(','),spans[j]) for g in group for j,s,_,p in [pairs[g][f,d]]))
    for bound in [False,True]:
        D=defaultdict(list)
        for g in sorted(group):
            a,b=[score(g,f,-1,bound)*score(g,f,1) for f in ['M14','M30']]
            D[orders[g]].append(a-b)
        v=list(map(mean,D.values()))
        if len(v)>1:
            delete=[mean(v[:i]+v[i+1:]) for i in range(len(v))]
            print('bound',bound,mean(v),sum(x>0 for x in v),min(delete),max(delete),dict(D))
for g in sorted(gs):
    j,s,gap,p=pairs[g]['M14',-1]
    if spans[j] or 'SPW' in p.split(','):
        print('upstream',g,orders[g],j,s,gap,p,spans[j],j in ok,pairs[g]['M14',1])
for r in rows(open('../../P114/rows.tsv')):
    assert score(r['genome'],r['group'],1)==int(r['profile'])
print('Downstream calls recovered')
for g in sorted(gs):
    for (f,d),(j,s,gap,p) in pairs[g].items():
        if j in c:
            print('focal neighbour',g,f,d,c[j]['f'],gap,p)
assert all(pairs[g]['M14',-1][0] in c for g in gs if score(g,'M14',-1))
assert all('VKOR' in p.split(',') for g in gs for j,s,gap,p in [pairs[g]['M14',-1]] if 'SPW' in p.split(','))
