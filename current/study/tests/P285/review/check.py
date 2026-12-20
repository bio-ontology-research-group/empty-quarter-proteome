from pathlib import Path
import random,re,gzip,csv,collections
from Bio.SeqUtils.ProtParamData import kd
from Bio import SeqIO
tests=Path(__file__).resolve().parents[2]
lit=tests.parent/'literature'
def hit(s):
    v=[round(kd[a]*10) for a in s]
    return any(sum(v[i:i+19])>=304 for i in range(len(v)-18))
def parts(s):
    m,=re.finditer('(?=C..CH)',s)
    return s[:35],s[35:m.start()]
bad=set((lit/'P122/blacklist').read_text().split())
for f in ['signalp','alpha']:
    hits=[]
    for rec in (lit/'P122'/f'{f}.fasta').read_text().split('>')[1:]:
        key,s,t=rec.strip().splitlines()
        if '>'+key in bad or len(s)<87 or set(s)-kd.keys(): continue
        if f=='signalp':
            if '|SP|' not in key: continue
        elif not any(90<=m.start()+1+m.end()<=156 for m in re.finditer('H+|h+',t)): continue
        hits.append(hit(s[35:87]))
    print(f,sum(hits),len(hits))
    assert len(hits)>=20 and (sum(hits)/len(hits)<=.1 if f=='signalp' else sum(hits)/len(hits)>=.4)
for rec in SeqIO.parse(lit/'P285/controls/controls.fa','fasta'):
    print(rec.id,list(map(hit,parts(str(rec.seq)))))
def table(n,name):
    return {r['gene']:r for r in csv.DictReader(open(tests/n/name),delimiter='\t')}
calls=table('P044','calls.tsv')
orders=table('P062','results.tsv')
with gzip.open(tests/'P044/members.gz','rt') as h:
    next(h)
    seq={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(h,'fasta')}
assert seq.keys()==calls.keys()==orders.keys()
def shuffled(s):
    a=list(s)
    n=0
    for _ in range(1000):
        rng.shuffle(a)
        n+=hit(a)
    return n/1000
for ranked in [True,False]:
    genes=sorted(k for k,r in calls.items() if r['use']=='True' and (r['context']=='ranked')==ranked)
    print('ranked',ranked,len(genes),len(set(seq[k] for k in genes)))
    for clean in [False,True]:
        g=[k for k in genes if not clean or calls[k]['flag']=='False']
        rep={}
        for k in g:
            o=orders[k]['order']
            if o.startswith('o__') and len(o)>3: rep.setdefault(o,k)
        for group in [g,list(rep.values())]:
            a=[parts(seq[k]) for k in group]
            print(clean,len(group),collections.Counter(tuple(map(hit,p)) for p in a))
            if not clean:
                for intervals in zip(*a):
                    rng=random.Random(285)
                    print(sum(map(shuffled,intervals))/len(group))
