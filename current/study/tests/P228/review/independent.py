"""Run from the review directory. Uses P129 alignment settings only."""
import csv, subprocess, io, itertools
from collections import Counter
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices

def read(path):
    with open('../../'+path) as f:
        return list(csv.DictReader(f,delimiter='\t'))

def seq(path):
    return {r.id:str(r.seq) for r in SeqIO.parse('../../'+path,'fasta')}

ref=seq('P043/pilot.fa')['1W7D']
assert ref[117:119]=='DV'
local=Align.PairwiseAligner(mode='local', substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11, extend_gap_score=-1)

def call(s,mask=True):
    data=f'>reference\n{ref}\n>query\n{s}\n'
    result=subprocess.check_output(['hmmalign','--outformat','afa','../../P043/fas.hmm','-'],input=data,text=True)
    a,b=[str(r.seq) for r in SeqIO.parse(io.StringIO(result),'fasta')]
    x=y=0
    site=[]
    for u,v in zip(a,b):
        x+=u.isalpha()
        y+=v.isalpha()
        if u.isalpha() and x in [118,119]:
            assert u.isupper()
            if v.isupper(): site.append(y-1)
    if len(site)!=2 or site[1]!=site[0]+1: return '?'
    alns=local.align(ref[:117]+'XX'+ref[119:] if mask else ref,s)
    try:
        if not 1<=len(alns)<=9999: return '?'
    except OverflowError: return '?'
    for aln in alns:
        if not any(i<=117 and j>=119 and k+117-i==site[0] for (i,j),(k,l) in zip(*aln.aligned)):
            return '?'
    return s[site[0]:site[0]+2]

assert call(ref)=='DV' and call(ref[:117]+'AA'+ref[119:])=='AA'
picks={}
for r in sorted(read('P043/calls.tsv'),key=lambda r:(-float(r['quality']),r['id'])):
    if r['complete']=='1' and r['order']:
        picks.setdefault(r['order'],r['id'])
    assert (r['pick']=='1')==(picks.get(r['order'])==r['id'])
m=seq('P043/all.fa')
q=seq('P226/target.fa')
rows=[]
for r in read('P227/joined.tsv'):
    if r['joint']==r['short']=='True':
        s=q[r['gene']]
        assert len(s)==int(r['length'])
        rows.append((r['order'].removeprefix('o__'),r['cluster'],r['mag'],call(s),r['codon'],call(s,False),'DI' in s or 'DV' in s))
orders=sorted(picks.keys() & {r[0] for r in rows})
hits={'DI','DV'}
mh={o:call(m[picks[o]]) for o in orders}
for o in sorted({r[0] for r in rows}):
    sub=[r for r in rows if r[0]==o]
    pos={r[2] for r in sub if r[3] in hits}
    maybe={r[2] for r in sub if r[3]=='?'}
    print(o,mh.get(o,'absent'),len(pos),len(pos|maybe),len(set(r[2] for r in sub)),Counter(r[3] for r in sub))
for ds in [rows,[r for r in rows if r[4]=='ATG']]:
    print('total, shared, stable, plain stable, anywhere',len(ds),sum(r[0] in orders for r in ds),sum(r[3] in hits for r in ds),sum(r[5] in hits for r in ds),sum(r[6] for r in ds))
    for omit in [None]+orders:
        valid=[r for r in ds if r[0] in orders and r[0]!=omit and r[3] in hits]
        def witness(n):
            for subset in itertools.combinations(valid,n):
                if all(len({r[k] for r in subset})==n for k in range(3)) and any(mh[r[0]] in hits for r in subset):
                    return [r[0] for r in subset]
        print('omit',omit,'witness',next((w for n in range(len(orders),0,-1) if (w:=witness(n))),None))
