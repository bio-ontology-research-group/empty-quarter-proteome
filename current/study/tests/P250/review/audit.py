from collections import Counter
from itertools import permutations
from fractions import Fraction
from math import comb,factorial
from pathlib import Path
import gzip,re,sys
base=Path('../../P045')
old=Path('../../../../analysis')
def identities(a,b):
    return sum(i==j for i,j in zip(a,b))
def tail(a,b):
    # Number of nonattacking rook placements on same-letter blocks.
    n=len(a)
    k=identities(a,b)
    if k==0:return Fraction(1)
    coefficients=[1]
    for c,u in Counter(a).items():
        v=b.count(c)
        new=[0]*(len(coefficients)+min(u,v))
        for t in range(min(u,v)+1):
            mul=comb(u,t)*comb(v,t)*factorial(t)
            for i,x in enumerate(coefficients):new[t+i]+=mul*x
        coefficients=new
    return Fraction(sum((-1)**(t-k)*comb(t-1,k-1)*coefficients[t]*factorial(n-t) for t in range(k,len(coefficients))),factorial(n))
def mask(s):
    offsets=[m.start() for m in re.finditer('(?=C..C.{17}C..C)',s)]
    if len(offsets)==1 and offsets[0]+25<len(s):
        i=offsets[0]
        return s[i+1:i+3]+s[i+4:i+15]+s[i+16:i+21]+s[i+22:i+24]
for a in ('ABCABA','AABBCC','AABCDE'):
    for b in set(permutations('AABBCD')):
        assert tail(a,b)==Fraction(sum(identities(a,x)>=identities(a,b) for x in permutations(b)),720)
seq=(base/'1TJL.fa').read_text().splitlines()[1]
ref=mask(seq)
i=seq.index('C')
assert len(ref)==20 and mask(seq[:i+15]+'A'+seq[i+16:i+25]+'A'+seq[i+26:])==ref
assert tail(ref,ref)<Fraction(1,10**8) and tail(ref,ref[::-1])>Fraction(1,20)
print(sys.version,'toy, reference, changed pair and reversal passed')
focal={r.split()[1] for r in open(base/'ids')}
known={g for _,g,b,l,*_ in map(str.split,open(base/'hits.tsv')) if float(b)>=40 and int(l)>=50}
bad=set((old/'revision/flags/mag_exclusion_union.txt').read_text().split())
orders={s.split()[0]:s.split('\t')[-1].split(';')[3] for s in (old/'sorting_draft/inputs/taxonomy_r232.tsv').read_text().splitlines()[1:]}
def genome(g):return g.split('::')[0]
def summary(ids):
    bins=set(map(genome,ids))
    return len(ids),len(bins),len({orders[g] for g in bins if len(orders[g])>3})
length={}
scores={}
with gzip.open(base/'members.gz','rt') as stream:
    for h in stream:
        assert h.startswith('>')
        s=next(stream).strip()
        if not (110<=len(s)<=190 and ';partial=00;' in h and re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',s)):continue
        word=mask(s)
        if word:
            g=h[1:].split()[0]
            assert g not in length
            length[g]=len(s)
            if g not in focal:scores[g]=(tail(ref,word),tail(ref,word[::-1]))
cut=Fraction(1,20*len(scores))
F=focal & length.keys()
P={g for g,(a,b) in scores.items() if a<=cut}
R={g for g,(a,b) in scores.items() if b<=cut}
K=known & scores.keys()
M={g for g in scores if genome(g) in set(map(genome,F))}
C=P-known
print('threshold',cut,'proteins bins named_orders')
for label,ids in [('focal',F),('nonfocal',scores),('pass',P),('reverse',R),('known',K),('known pass',K&P),('P249 comparison',K&M),('P249 recovered',K&M&P),('new',C),('shared all nonhits',M-known),('shared new',C&M)]:
    print(label,*summary(ids))
for ids in [M-known,C&M]:
    clean={g for g in ids if genome(g) not in bad and len(orders[genome(g)])>3}
    close={(g,f) for g in clean for f in F if genome(g)==genome(f) and abs(length[g]-length[f])<=20}
    unlink={(g,f) for g,f in close if g.rsplit('_',1)[0]!=f.rsplit('_',1)[0]}
    print('clean',*summary(clean))
    for label,pairs in [('length',close),('distinct contigs',unlink)]:
        print(label,*summary({g for g,f in pairs}),'focals',len({f for g,f in pairs}))
prior={line.split('\t',1)[0] for line in open('../../P249/results.tsv')}
print("prior missing eligible",len(F-prior),len(K-prior),"prior extra focal",len((prior&focal)-F))
assert prior & known & scores.keys()==K&M and prior & focal & length.keys()==F
print('P249 ID check passed')
