"""Run python3 review/count.py from tests/P241. No neighbour profiles used."""
import gzip
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product

family = '58Sr1__single_SemiBin_123::58Sr1_980504_63'

def profiles(path):
    hits = defaultdict(lambda: defaultdict(list))
    for line in open(path):
        if line.startswith('#'):
            continue
        row = line.split()
        accession = row[4].split('.')[0]
        if Fraction(int(row[16])+1-int(row[15]),int(row[5])) >= Fraction(7,10):
            hits[row[0]][accession].append((int(row[17]),int(row[18])))
    return {i for i,h in hits.items() if any(a[1]<b[0] for a,b in product(h['PF01565'], h['PF08031']))}

def similar(x,y):
    return abs(len(y)-len(x))*4 <= len(x) and abs(charge(x)-charge(y))<=Fraction(1,20)

def charge(x):
    return Fraction(sum(aa in 'DEKR' for aa in x),len(x))

assert profiles('pilot.dom') == {l[1:].strip() for l in open('../P240/refs') if l.startswith('>')}
assert similar('A'*400,'D'*25+'A'*475)
assert not similar('A'*400,'D'*26+'A'*474)
assert not similar('A'*400,'A'*501)

taxonomy = dict(map(str.split,open('taxonomy')))
focal = defaultdict(set)
for line in open('../P046/ids'):
    b,i=line.split()
    if b in taxonomy:
        focal[b].add(i)
assert set(focal)==set(taxonomy)
unflagged=set()
for k in (-1,0,1):
    for line in open(f'../P046/{k}.tsv').readlines()[1:]:
        ident,b,order,n,flag,*_=line.split('\t')
        if b in taxonomy:
            assert ident in focal[b] and len(focal[b])==int(n)
            if flag=='False':
                unflagged.add(b)
dual = profiles('pool.dom')
rows = {}
wanted=set()
with gzip.open('candidates.gz','rt') as f:
    for line in f:
        i,j,af,nf,g,x,y=line.split()
        if i not in dual:
            continue
        b=i.split('::')[0]
        assert (i in focal[b])==(af==family), i
        assert j.startswith(b+'::') and i not in rows
        rows[i]=(b,j,int(g),int(x),int(y))
        wanted.update((i,j))
assert set(rows)==dual
seq={}
with gzip.open('members.gz','rt') as f:
    for header in f:
        i=header.strip()[1:]
        s=next(f).strip()
        if i in wanted:
            assert i not in seq and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
            seq[i]=s
groups=defaultdict(lambda:[[],[]])
for i,(b,j,g,x,y) in rows.items():
    if i in seq and j in seq and 3*(len(seq[i])+1)==x and 3*(len(seq[j])+1)==y:
        groups[b][i not in focal[b]].append(i)
print('dual',len(dual),'complete focal, other',*[sum(len(t[k]) for t in groups.values()) for k in (0,1)])
counts=defaultdict(Counter)
expected=Counter()
print('bin order copies focal alternative disjoint matched extra nonnegative_matched',file=(out:=open('review/bins.tsv','w')))
for b,(A,B) in sorted(groups.items()):
    d=m=e=p=0
    for a,c in product(A,B):
        _,j,g,*_=rows[a]
        _,k,h,*_=rows[c]
        if len({a,j,c,k})!=4:
            continue
        expected[tuple(map(str,(b,taxonomy[b],len(focal[b]),b not in unflagged,a,j,c,k,g,h,int(abs(g-h)<=100 and similar(seq[a],seq[c])),int(similar(seq[j],seq[k])))))]+=1
        d+=1
        if abs(g-h)<=100 and similar(seq[a],seq[c]):
            m+=1
            e+=similar(seq[j],seq[k])
            p+=min(g,h)>=0
    if A:
        print(b,taxonomy[b],len(focal[b]),len(A),len(B),d,m,e,p,file=out)
    if b in unflagged and m:
        counts['unflagged'][taxonomy[b],len(focal[b])>1]+=1
    for label,value in zip(('focal','alternative','both','disjoint','matched','extra','nonnegative_matched'),(A,B,A and B,d,m,e,p)):
        if value:
            counts[label][taxonomy[b],len(focal[b])>1]+=1
out.close()
for label in ('focal','alternative','both','disjoint','matched','extra','nonnegative_matched','unflagged'):
    data=counts[label]
    print(label,'bins orders',sum(data.values()),len({o for o,t in data}),'single then multiple',[(sum(n for (o,t),n in data.items() if t==k),sum(t==k for o,t in data)) for k in (False,True)])
    if label in ('disjoint','matched'):
        print(sorted(data.items()))

assert expected==Counter(tuple(line.split()) for line in open('coverage.tsv').readlines()[1:])
print('all rows agree',sum(expected.values()))
