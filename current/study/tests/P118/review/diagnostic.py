"""Reproduce the descriptive positional check using HMMER alignment summaries."""
from pathlib import Path
import csv, subprocess, collections
base = Path(__file__).resolve().parent.parent
with (base/'proteins.tsv').open() as f:
    data = {row['Entry']:row for row in csv.DictReader(f, delimiter='\t')}
pairs = {k for k,v in data.items() if 'PF00027' in v['Pfam'].split(';')}
controls = set(sorted(k for k,v in data.items() if v['Pfam']=='PF06210;')[:50])
seq = {}
for block in (base/'seq.fa').read_text().split('>')[1:]:
    key, s = block.strip().split('\n')
    assert key not in seq and len(s) == int(data[key]['Length'])
    seq[key] = s
assert len(pairs)==len(controls)==50 and seq.keys()==pairs|controls
def hits(p):
    out = subprocess.check_output(['hmmsearch','--cut_ga','--cpu','1',str(base/(p+'.hmm')),str(base/'seq.fa')],text=True)
    env = {}
    for hit in out.split('>> ')[1:]:
        key = hit.split()[0]
        rows = [line.split() for line in hit.splitlines() if line.split()[1:2] == ['!']]
        assert len(rows)==1 and key not in env
        env[key] = tuple(map(int,rows[0][12:14]))
    orig = [r.split() for r in (base/(p+'.dom')).read_text().splitlines() if not r.startswith('#')]
    assert len(orig)==len(env) and all(env[t[0]] == (int(t[19]),int(t[20])) for t in orig)
    return env
a,b = hits('PF00027'), hits('PF06210')
assert a.keys()==pairs and b.keys()==seq.keys()
assert all(1<=a[k][0]<=a[k][1]<b[k][0]<=b[k][1]<=len(seq[k]) for k in pairs)
print('PF00027 then PF06210',len(pairs),'unique sequences',len({seq[k] for k in pairs}))
print('intervening residues',collections.Counter(b[k][0]-a[k][1]-1 for k in pairs))
print('PF06210 alone',len(controls))
