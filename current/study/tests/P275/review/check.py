from pathlib import Path
import csv, subprocess, ast, gzip, io
from Bio import SeqIO
from collections import Counter, defaultdict
from itertools import combinations, product
from statistics import mean

def compare(x,y):
    n=len(x)
    assert n==len(y)
    same=sum(a==b for a,b in zip(x,y))
    expected=sum(Counter(x)[a] for a in y)
    return same*n, same*n-expected

def edges(a,b):
    return tuple(tuple(sum(pair) for pair in zip(*(compare(x,y) for x,y in zip(a,b[::sign])))) for sign in [1,-1])

def diff(a,b):
    d,s=edges(a,b)
    return d[1]-s[1]

p=('ACAC','CACA')
q=('ACAC','ACAC')
assert diff(p,p)==32 and diff(p,p[::-1])==-32 and diff(q,q)==diff(q,p)==0
print('Synthetic pilots passed')
src=Path('../../P031')
def table(f):
    with open(f) as stream:
        return list(csv.DictReader(stream,delimiter='\t'))
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in table('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
records=SeqIO.to_dict(SeqIO.parse(src/'real.fa','fasta'))
intervals=defaultdict(list)
for line in open(src/'hits.tsv'):
    if line.startswith('#'):continue
    t=line.split()
    assert t[4]=='PF07485.18'
    intervals[t[0]].append(tuple(map(int,t[17:19])))
reps={}
classes={}
calls=table(src/'calls.tsv')
assert len(calls)==len(records)==len(intervals)==51
for r in sorted(calls,key=lambda x:x['gene']):
    g=r['gene']
    rec=records[g]
    complete='partial=00' in rec.description and set(str(rec.seq))<=set('ACDEFGHIKLMNPQRSTVWY')
    assert str(complete)==r['complete']
    if not complete: continue
    c,o=tax[r['genome']][2:4]
    assert o==r['order'] and classes.setdefault(o,c)==c
    assert intervals[g]==ast.literal_eval(r['DUF']) and intervals[g][0][1]<intervals[g][1][0]
    reps.setdefault(o,g)
assert len(reps)>=8
model=Path('profile.hmm')
profile=gzip.open(src/"PF07485.gz").read()
assert b"PF07485.18" in profile
model.write_bytes(profile)
aln={}
for o,g in reps.items():
    print(o,classes[o],g)
    for k,(a,b) in enumerate(intervals[g]):
        fasta='>copy\n'+str(records[g].seq[a-1:b])+'\n'
        out=subprocess.check_output(['hmmalign','--outformat','afa',model,'-'],input=fasta,text=True)
        s=str(SeqIO.read(io.StringIO(out),'fasta').seq)
        aln[o,k]=''.join(x for x in s if x.isupper() or x=='-')
        assert len(aln[o,k])==121
model.unlink()
core=[i for i in range(10,111) if all(s[i]!='-' for s in aln.values())]
n=len(core)
print('core',n,'excluded',sorted(set(range(11,112))-{i+1 for i in core}))
assert n>=70
chains={o:tuple(''.join(aln[o,k][i] for i in core) for k in (0,1)) for o in reps}
pairs={(i,j):edges(chains[i],chains[j]) for i,j in combinations(reps,2)}
scale=100/(2*n*n)
for idx in (0,1):
    print(('raw','adjusted')[idx],*[mean(r[k][idx] for r in pairs.values())*scale for k in (0,1)])
D={ij:d[1]-s[1] for ij,(d,s) in pairs.items()}
loo=[mean(v for ij,v in D.items() if o not in ij)*scale for o in reps]
pos=sum(x>0 for x in D.values())
print('delta',mean(D.values())*scale,'positive',pos,len(D),'LOO',min(loo),max(loo),'range',min(D.values())*scale,max(D.values())*scale)
assert mean(D.values())*scale>=10 and pos>=.8*len(D) and min(loo)>0
tail=0
for signs in product([-1,1],repeat=len(reps)):
    z=dict(zip(reps,signs))
    tail+=sum(z[i]*z[j]*d for (i,j),d in D.items())>=sum(D.values())
print('tail',tail,2**len(reps),tail/2**len(reps))
assert tail/2**len(reps)<=.05
byclass=defaultdict(list)
for (i,j),d in D.items():
    if classes[i]!=classes[j]:
        byclass[tuple(sorted([classes[i],classes[j]]))].append(d)
for pair,ds in byclass.items(): print(pair,len(ds),mean(ds)*scale)
print('class balanced',mean(mean(ds) for ds in byclass.values())*scale)
assert mean(mean(ds) for ds in byclass.values())>0
