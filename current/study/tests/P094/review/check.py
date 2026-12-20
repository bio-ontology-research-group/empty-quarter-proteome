from pathlib import Path
from collections import defaultdict, Counter
import csv,gzip
from fractions import Fraction
root=Path(__file__).resolve().parents[1]
def rows(h):
    return csv.reader(h,delimiter='\t',quoting=csv.QUOTE_NONE)
tax=rows(open(root/'../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'))
next(tax)
orders={x[0]:x[3].split(';')[3] for x in tax if len(x[3].split(';'))>3}
exclude=set((root/'../P093/genomes').read_text().split())
F='V45PRr1__self_SemiBin_488::V45PRr1_161295_16'
near=set()
windows={}
for x in rows(gzip.open(root/'../P058/window.gz','rt')):
    key=(x[0],x[1],int(x[2]))
    assert key not in windows
    windows[key]=x
pairs=defaultdict(list)
for (g,c,i),x in windows.items():
    if x[7]!=F and 'Sulfate_transp' not in x[14]:continue
    for j in range(i-2,i+3):near.add((g,c,j))
    if x[7]!=F or g in exclude or orders.get(g,'o__') in {'o__',''}:continue
    y=windows.get((g,c,i+int(x[5]+'1')))
    if y and y[5]==x[5] and y[14]=='Usp':
        pairs[g].append((y,all((g,c,j) in windows for j in range(i-2,i+3))))
T={g:v[0][0] for g,v in pairs.items() if len(v)==1 and v[0][1]}
def count(genomes):
    return len(genomes),len({orders[g] for g in genomes}),len({T[g][7] for g in genomes}-{'','-'})
def gate(genomes,limits):
    print('genomes orders families',count(genomes))
    if any(n<k for n,k in zip(count(genomes),limits)):raise SystemExit('coverage stop')
prior_orders={orders[g] for g in exclude}
print("If excluding entire P093 orders before retrieval",count([g for g in T if orders[g] not in prior_orders]))
gate(T,(30,10,6))
assert set(T)==set((root/'genomes').read_text().split())
assert {x[6] for x in T.values()}=={x['id'] for x in csv.DictReader(open(root/'targets.tsv'),delimiter='\t')}
def fasta(lines):
    key=None
    for line in lines:
        if line.startswith('>'):
            if key:yield key,head,seq
            key=line[1:].split()[0]
            head=line.strip()
            seq=''
        else:seq+=line.strip()
    if key:yield key,head,seq
U={}
for x in rows(open(root/'usp.tsv')):
    assert x[0] in T and x[14]=='Usp' and x[6] not in U
    U[x[6]]=x
for x in T.values():assert x==U[x[6]]
seq={}
good=set()
for k,h,s in fasta(gzip.open(root/'members.gz','rt')):
    assert k not in seq
    seq[k]=s.rstrip('*')
    x=U[k]
    assert h.split()[2:7:2]==[x[3],x[4],str(int(x[5]+'1'))]
    if ('partial=00;' in h and not set(s.removesuffix('*'))-set('ACDEFGHIKLMNPQRSTVWY') and
        int(x[4])-int(x[3])+1-3*len(seq[k]) in (0,3) and x[7] not in ('','-')):good.add(k)
actual={k:s for k,h,s in fasta(open(root/'all.fa'))}
assert actual==seq|{'rev_'+k:s[::-1] for k,s in seq.items()}
found=sum(x[6] in seq for x in T.values())
print('catalog retrieved good targets_retrieved',len(U),len(seq),len(good),found)
assert found>=.90*len(T)
hits=defaultdict(list)
for line in open(root/'all.dom'):
    if line.startswith('#'):continue
    a=line.split()
    assert a[4:6]==['PF00582.34','140'] and len(actual[a[0]])==int(a[2])
    hits[a[0]].append(tuple(map(int,a[17:19])))
print('reverse hits',sum(len(v) for k,v in hits.items() if k.startswith('rev_')))
assert all(len(v)<2 for k,v in hits.items() if k.startswith('rev_'))
eligible={k for k in good if len(hits[k])==2 and sorted(hits[k])[0][1]<sorted(hits[k])[1][0]}
controls=defaultdict(set)
for k in eligible:
    x=U[k]
    if (x[0],x[1],int(x[2])) not in near:controls[x[0]].add(k)
def dist(a,b):
    A,B=map(Counter,(a,b))
    n,m=len(a),len(b)
    return Fraction(sum(abs(A[l]*m-B[l]*n) for l in A.keys()|B.keys())+abs(m-n)*m,n*m)
M={}
for g,x in T.items():
    k=x[6]
    if k not in eligible:continue
    options=[(dist(seq[k],seq[j]),j) for j in controls[g] if U[j][7]!=x[7] and 10*abs(len(seq[k])-len(seq[j]))<=len(seq[k])]
    if options:M[g]=min(options)
print('target doubles',sum(x[6] in eligible for x in T.values()))
gate(M,(25,8,5))
import numpy as np
model=defaultdict(list)
for line in open(root/'all.dom'):
    if not line.startswith('#'):
        a=line.split()
        model[a[0]].append((int(a[17]),int(a[16])-int(a[15])+1))
def asym(k):
    first,last=sorted(model[k])
    return first[1]-last[1]
def means(sub,by):
    parts=defaultdict(list)
    for g in sub:
        b=asym(M[g][1])
        parts[by[g]].append([asym(T[g][6])-b,b])
    return np.array([np.mean(parts[k],axis=0) for k in sorted(parts)])
fam={g:T[g][7] for g in M}
v=means(M,orders)
print('delta control',v.mean(axis=0))
print('CI',np.quantile(np.random.default_rng(94).choice(v[:,0],(10000,len(v))).mean(axis=1),[.025,.975]))
for by in [orders,fam]:
    omissions=[means([g for g in M if by[g]!=k],orders)[:,0].mean() for k in {by[g] for g in M}]
    print('omission',min(omissions),max(omissions))
print('equal families',means(M,fam)[:,0].mean())
cut=np.quantile([float(d) for d,j in M.values()],.75)
kept=[g for g in M if float(M[g][0])<=cut]
print('trimmed',count(kept),means(kept,orders).mean(axis=0))
