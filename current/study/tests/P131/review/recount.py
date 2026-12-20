"""Recount P131 from original P046 alignment and split files."""
import csv, json
from collections import Counter
from pathlib import Path
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices

base = Path(__file__).resolve().parents[2] / 'P046'
msa = {r.id:str(r.seq).upper() for r in SeqIO.parse(base/'all.aln','fasta')}
def cols(name):
    return [i for i,c in enumerate(msa[name]) if c!='-']
def seq(name):
    return msa[name].replace('-','')
refs = [('GilR',124),('AknOx',129)]
column, = {cols(name)[p] for name,p in refs}
align = Align.PairwiseAligner(mode='local', substitution_matrix=substitution_matrices.load('BLOSUM62'),
                             open_gap_score=-11,extend_gap_score=-1)
def evaluate(s, recorded=None):
    positions = set()
    for i,(name,p) in enumerate(refs):
        template = list(seq(name))
        template[p] = template[p-60] = 'X'
        h = align.align(''.join(template),s)[0]
        mapping = {}
        for (a,b),(x,y) in zip(*h.aligned):
            mapping.update(zip(range(a,b),range(x,y)))
        matches = sum(template[k]==s[v] for k,v in mapping.items() if 1<=abs(k-p)<=10)
        pos = mapping.get(p,-1)
        if recorded:
            score,n,_,j,_,f = recorded[i]
            assert (score,n,j,f)==(h.score,len(mapping),pos,matches)
        if h.score<150 or len(mapping)<250 or pos<0 or matches<4:
            return None
        positions.add(pos)
    return positions.pop() if len(positions)==1 else None

for name,aa in zip(['GilR','AknOx','At28'],'CCH'):
    j = evaluate(seq(name))
    assert j!=None and cols(name)[j]==column and seq(name)[j]==aa
    assert evaluate(seq(name)[::-1]) is None

rows=[]
for part in ['0','1','-1']:
    for r in csv.DictReader(open(base/(part+'.tsv')),delimiter='\t'):
        name=r['gene']
        if r['pair']=='?':
            assert name not in msa
            continue
        s=seq(name)
        assert evaluate(s[::-1]) is None
        pos=evaluate(s,json.loads(r['maps']))
        state='missing' if pos is None else 'discordant' if cols(name)[pos]!=column else s[pos]
        rows.append((part,r['order'],r['flag']=='True',r['copies']=='1',r['pair']!='-',state))
assert len(rows)==len(msa)-3
def show(label,group):
    counts=Counter(r[-1] for r in group)
    n=len(group)
    v=counts['V']+counts['I']
    m=counts['missing']+counts['discordant']
    print(label,n,n-m,v,v+m,dict(counts))
for sole in [True,False]:
    for clean in [False,True]:
        subset=[r for r in rows if (not sole or r[3]) and (not clean or not r[2])]
        show(('sole' if sole else 'all','clean' if clean else 'full'),subset)
        for part in ['0','1','-1']:
            show(part,[r for r in subset if r[0]==part])
        for old in [True,False]:
            show(('paired',old),[r for r in subset if r[4]==old])
        if sole:
            for order,n in Counter(r[1] for r in subset).items():
                if n>=10:
                    show(order,[r for r in subset if r[1]==order])
