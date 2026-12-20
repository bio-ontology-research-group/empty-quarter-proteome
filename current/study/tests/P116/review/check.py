from pathlib import Path
import gzip, csv, os
from collections import Counter
os.chdir(Path(__file__).resolve().parents[1])
p=Path('../P043')
kd=dict(zip('IVLFCMAGTSWYPHDENQKR',[45,42,38,28,25,19,18,-4,-7,-8,-9,-13,-16,-32,-35,-35,-35,-35,-39,-45]))
def records(raw):
    for rec in raw.strip().split('>')[1:]:
        yield rec.strip().splitlines()
def fasta(name):
    rows=list(records(Path(name+'.fa').read_text()))
    a=dict(rows)
    assert len(a)==len(rows)
    return a
def signals(path,seq):
    chains={}; sp={}
    for line in Path(path).read_text().splitlines():
        ident,_,kind,a,b,*_=line.split('\t')
        if kind=='Chain':
            assert ident not in chains and int(b)==len(seq[ident])
            chains[ident]=int(a)
        else:
            assert kind=='Signal peptide' and a=='1' and ident not in sp
            sp[ident]=int(b)
    assert chains.keys()==seq.keys()
    assert all(chains[i]==1+sp.get(i,0) for i in seq)
    return sp
groups={} 
for h,s,t in records(Path('ref.fa').read_text()):
    i,g,c,_=h.split('|')
    if g not in ('POSITIVE','NEGATIVE') or set(s)-kd.keys(): continue
    if c=='SP': lab='SP'
    elif c=='NO_SP' and 'M' in t[:40]: lab='TM'
    elif c=='NO_SP' and 'M' not in t: lab='NC'
    else: continue
    groups.setdefault((g,lab),[]).append((g+'_'+lab+'_'+i,s))
models=['gramp','gramn']
for name,n in [('tiny',1),('pilot',20)]:
    seq=fasta(name)
    assert seq==dict(pair for L in groups.values() for pair in L[:n])
    for g,m in zip(['POSITIVE','NEGATIVE'],models):
        sp=signals(name+'.'+m,seq)
        for lab in ['SP','TM','NC']:
            hits=sum(i in sp for i,s in groups[g,lab][:n])
            print(name,m,lab,hits,n)
            if n==20: assert hits>=15 if lab=='SP' else hits<=4
meta={row['id']:row for row in csv.DictReader(open(p/'calls.tsv'),delimiter='\t')}
starts={}
for l in (p/'allga.dom').read_text().splitlines():
    if l.startswith('#'): continue
    z=l.split()
    assert z[0] not in starts and z[4]=='PF02469.29' and z[10]=='1'
    starts[z[0]]=int(z[17])
assert starts.keys()==meta.keys()
seq={}; ids=[]
for h,*rest in records(gzip.open(p/'members.gz','rt').read()):
    if not rest: continue
    i=h.split()[0]; s=''.join(rest).rstrip('*')
    assert ('partial=00' in h)==bool(int(meta[i]['complete']))
    if 'partial=00' in h:
        assert s[0]=='M' and set(s)<=kd.keys() and len(s)==int(meta[i]['length'])
        seq[i]=s; seq['rev'+i]='M'+s[:0:-1]; ids.append(i)
assert seq==fasta('target') and len(ids)==169 and len(meta)==177
orders={meta[i]['order'] for i in ids}
pick={min((i for i in ids if meta[i]['order']==o),key=lambda i:(-float(meta[i]['quality']),i)) for o in orders}
assert pick=={i for i,r in meta.items() if r['pick']=='1'} and len(pick)==20
print('target sequences checked')
sp=[signals('target.'+m,seq) for m in models]
classes=[dict(csv.reader(open(m+'.tsv'),delimiter='\t')) for m in models]
for a,b in zip(sp,classes):
    assert b.keys()==seq.keys() and a.keys()=={i for i in seq if b[i]=='SignalPeptide'}
def joint(i):
    return all(0<a.get(i,0)<starts[i.removeprefix('rev')] for a in sp)
def hydrophobic(i):
    return max(sum(map(kd.get,seq[i][k:k+19])) for k in range(22))>=304
for prefix in ['','rev']:
    for subset in [pick,ids]:
        L=[prefix+i for i in subset]
        print(prefix or 'native',len(L),'joint',sum(map(joint,L)),'KD',sum(map(hydrophobic,L)),'both KD and joint',sum(joint(i) and hydrophobic(i) for i in L))
        print(Counter(tuple(c[i] for c in classes) for i in L))
        print('pass position', [sum(0<a.get(i,0)<starts[i.removeprefix('rev')] for i in L) for a in sp])
        print('same predicted cleavage',sum(joint(i) and sp[0][i]==sp[1][i] for i in L))
for o in sorted(orders):
    print('omit',o,*[f'{sum(map(joint,L))}/{len(L)}' for subset in (pick,ids) for L in [[i for i in subset if meta[i]["order"]!=o]]])
