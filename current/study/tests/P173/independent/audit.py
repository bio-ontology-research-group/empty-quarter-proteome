from collections import defaultdict, Counter, namedtuple
import gzip,csv,runpy
from pathlib import Path
src=Path('../../../../analysis/sorting_draft')
markers=runpy.run_path('../../P055/cohort.py')
P,B=markers['P'],markers['B']
Q='V27PRr2__self_SemiBin_274::V27PRr2_461160_4'
M,A,S='BPD_transp_1','ABC_tran','SBP_bac_11'
Gene=namedtuple('Gene','family strand span domains')
def check(w):
    s=w[0].strand
    direction={'+':1,'-':-1}[s]
    def role(i,r):
        g=w[i*direction]
        return g.strand==s and g.domains & {M,A,S}=={r} and (r==A or 540<=g.span<=(1350 if r==M else 1800))
    if any(i*direction not in w for i in range(-2,4)): return 'partial',''
    if not role(0,M): return 'excluded',''
    if w[direction].family!=Q or not role(1,M):return 'P',''
    if not role(2,A): return 'PQ',''
    return 'PQA',w[-direction].family if role(-1,S) else ''
for d,s in [(1,'+'),(-1,'-')]:
    w={i*d:Gene(f,s,900,{r}) for i,f,r in zip(range(-2,4),['x','y',P,Q,'a','z'],['',S,M,M,A,''])}
    assert check(w)==('PQA','y')
    w[d]=w[d]._replace(strand='+' if d<0 else '-')
    assert check(w)==('P','')
tax={}
with open(src/'inputs/taxonomy_r232.tsv') as h:
    next(h)
    for g,c,t,l in csv.reader(h,delimiter='\t'):
        tax[g]=(next((a[3:] for a in l.split(';') if a.startswith('o__')),''),float(c)>=90 and float(t)<=5)
bg=set()
windows=defaultdict(lambda:defaultdict(dict))
with gzip.open(src/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as h:
    for line in h:
        if not line.startswith((P+'\t',B+'\t')):continue
        f,g,k,m,o,j,x,y,s,gid,fam,*other=line.rstrip('\n').split('\t')
        if f==B:
            if o=='0':bg.add(g)
            continue
        w=windows[g][k,m]
        assert int(j)-int(m)==int(o) and int(o) not in w
        w[int(o)]=Gene(fam,s,int(y)-int(x)+1,set(other[5].split(',')))
        if not int(o):assert fam==P
pool=windows.keys()-bg
single={g for g in pool if len(windows[g])==1}
named={g for g in single if tax[g][0]}
print(len(windows),len(pool),len(single),len(named))
results=[]
for g in sorted(named):
    w=next(iter(windows[g].values()))
    if not results:print('pilot',g,w,check(w))
    results.append((*tax[g],*check(w)))
def summary(rows):
    for states in [('partial',),('excluded',),('P','PQ','PQA'),('PQ','PQA'),('PQA',)]:
        orders=Counter(o for o,h,status,f in rows if status in states)
        print(states,sum(orders.values()),len(orders),orders)
summary(results)
summary([r for r in results if r[1]])
for f in {r[3] for r in results if r[3]}:
    print(f,Counter(o for o,h,s,a in results if a==f))
for target in [('PQ','PQA'),('PQA',)]:
    den=Counter(o for o,h,s,a in results if s in ('P','PQ','PQA'))
    num=Counter(o for o,h,s,a in results if s in target)
    stats=[((sum(num.values())-num[o])/(sum(den.values())-den[o]),sum(num.values())-num[o],len(num.keys()-{o})) for o in den]
    print(target,min(stats),max(stats),min(x[1] for x in stats),min(x[2] for x in stats))
candidate='T8Dr1__single_SemiBin_53::T8Dr1_45003_1'
for g in sorted(named):
    w=next(iter(windows[g].values()))
    if check(w)[1]!=candidate:continue
    d=1 if w[0].strand=='+' else -1
    print(g,tax[g],w[-d],w[-2*d])
