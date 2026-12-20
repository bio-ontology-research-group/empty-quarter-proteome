from pathlib import Path
import gzip,csv
from collections import Counter
from fractions import Fraction
base=Path(__file__).resolve().parents[2]
def rows(p):
    with p.open() as f:
        yield from csv.DictReader(f,delimiter='\t')
tax={r['genome']:r for r in rows(base.parent.parent/'analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
family='F31Dr2__self_SemiBin_169::F31Dr2_574798_2'
seen=set()
orders=set()
for source,total in [('P258',54),('P260',26)]:
    path=base/source
    calls={}
    with gzip.open(path/'members.gz','rt') as f:
        for fam in f:
            gene,start,end,strand,attrs=next(f).strip()[1:].split(' # ')
            assert gene not in calls
            calls[gene]=(fam.strip()[1:],int(start),int(strand),attrs,next(f).strip())
    hits={(x[0],x[4].split('.')[0],int(x[2])) for line in (path/'domains').read_text().splitlines() if not line.startswith('#') and (x:=line.split())}
    data=[]
    for r in rows(path/'calls.tsv'):
        if r['pair']!='1': continue
        if source=='P258':
            if r['group']!='rows' or r['family']!=family: continue
            a,b=r['upstream'],r['gene']
        else:
            a,b=r['gene'],r['neighbor']
        g=a.split('::')[0]
        t=tax[g]
        assert g not in seen and r['order'] not in orders
        seen.add(g)
        assert r['order']==t['canonical_gtdb_r232_classification'].split(';')[3][3:]
        f,x,d,_,s=calls[a]
        _,y,e,_,u=calls[b]
        prefix,n=a.rsplit('_',1)
        assert f==family and d==e and d in (-1,1) and (y-x)*d>0 and b==prefix+'_'+str(int(n)+d)
        for gene,p in [(a,'PF07884'),(b,'PF03779')]:
            _,_,_,attrs,seq=calls[gene]
            assert 'partial=00' in attrs.split(';') and set(seq)<=set('ACDEFGHIKLMNPQRSTVWY')
            assert (gene,p,len(seq)) in hits
        data.append((r['order'],float(t['checkm_completeness'])>=90 and float(t['contamination'])<=5,s.count('C'),u.count('C')))
    assert len(data)==total
    orders.update(o for o,*_ in data)
    for hq in [False,True]:
        subset=[(o,a,b) for o,h,a,b in data if h or not hq]
        n=Counter(o for o,a,b in subset)
        k=Counter(o for o,a,b in subset if a+b<4)
        rates=[Fraction(k[o],n[o]) for o in n]
        print(source,hq,len(subset),sum(k.values()),len(n),sum(rates)/len(n),(sum(rates)-max(rates))/(len(n)-1),(sum(rates)-min(rates))/(len(n)-1),Counter((a,b) for o,a,b in subset))
