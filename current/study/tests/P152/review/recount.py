from pathlib import Path
import csv,gzip
from collections import Counter
root=Path(__file__).resolve().parents[3]
archive=root.parent/'analysis'
def table(path):
    with (gzip.open if path.suffix=='.gz' else open)(path,'rt') as f:
        yield from csv.DictReader(f,delimiter='\t')
def evidence(name):
    return table(archive/'revision/biology/evidence'/(name+'.tsv.gz'))
D='V57PRr2__self_SemiBin_108::V57PRr2_115942_2'
E='V35PRr2__self_SemiBin_3833::V35PRr2_73335_733'
W='F2Dr1__self_SemiBin_77::F2Dr1_2432081_2'
B='F28PRr2__single_SemiBin_115::F28PRr2_282506_29'
A='37PRr2__self_SemiBin_130::37PRr2_1365545_24'
bins={r['family']:set(r['catalogue_carrier_genomes'].split(',')) for r in evidence('family_carriers') if r['family'] in {E,W,B,D,A}}
order={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in evidence('taxonomy')}
calls=list(table(root/'tests/P019/calls.tsv'))
status={r['gene']:r['partial'] for r in calls}
genes={}
for r in table(archive/'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz'):
    k=r['genome'],r['contig'],int(r['index'])
    v=r['gene'],r['strand'],r['family'],r['pfam'],int(r['start']),int(r['end'])
    assert genes.setdefault(k,v)==v
centres=[k for k,v in genes.items() if v[2]==D]
assert Counter(genes[k][0] for k in centres)==Counter(r['gene'] for r in calls)
assert set(k[0] for k in centres)==bins[D]
events=Counter()
pairs=Counter()
hits=set()
partners={D}
gaps=[]
for g,c,i in centres:
    gene,s,*_=genes[g,c,i]
    assert s in '+-'
    step=1 if s=='+' else -1
    u,d=[genes.get((g,c,i+j*step)) for j in (-1,1)]
    full=status[gene]=='00'
    if not u or not d:
        events['missing',full]+=1
        continue
    same=u[1]==s==d[1]
    pf='CstA' in u[3] and 'ArsA_ATPase' in d[3]
    events[same,pf,full]+=1
    pairs[u[2],d[2],same,pf]+=1
    if same and pf:
        hits.add(g)
        partners.update((u[2],d[2]))
        x,y,z=[genes[g,c,j] for j in (i-1,i,i+1)]
        gaps.append((y[4]-x[5]-1,z[4]-y[5]-1)[::step])
        assert x[4]<y[4]<z[4]
print('same strand, Pfam pair, complete DUF',events)
print('pairs with Pfam hit',[(p,n) for p,n in pairs.items() if p[-1]])
print('gap ranges',[(min(x),max(x)) for x in zip(*gaps)])
print('hit bins',len(hits),'of',len(bins[D]),Counter(order[g] for g in hits))
for f in bins:
    print(f,len(hits&bins[f]),'hit bins in',len(bins[f]),'carriers')
shared=bins[E]&bins[W]
print('shared',len(shared),Counter(order[g] for g in shared))
for r in evidence('marker_calls'):
    if r['variable']=='km' and r['family'] in partners|{W}:
        print(r['family'],r['analysis'],r['direction'])
for analysis in ('original','same_batch'):
    east={r['family'] for r in evidence('marker_calls') if r['variable']=='km' and r['analysis']==analysis and r['direction']=='+'}
    positive={(u,d):n for (u,d,s,p),n in pairs.items() if s and p}
    print(analysis,len(positive),'pairs',len({u for u,d in positive}),'CstA',len({d for u,d in positive}),'ArsA')
    print('number of eastern markers per locus',Counter({k:sum(n for (u,d),n in positive.items() if len(east&{u,d,D})==k) for k in range(4)}))
