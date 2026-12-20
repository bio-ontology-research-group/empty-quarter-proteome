from pathlib import Path
import csv
from collections import Counter
def fasta(p):
    return {s.split()[0]:''.join(s.splitlines()[1:]) for s in Path(p).read_text().split('>')[1:]}
def domains(p):
    return [s.split() for s in Path(p).read_text().splitlines() if not s.startswith('#')]
ends={t[0]:int(t[18]) for t in domains('../../P237/all.dom') if (int(t[16])-int(t[15])+1)>=.7*int(t[5])}
x=[r for r in csv.DictReader(open('../../P237/results.tsv'),delimiter='\t') if r['held']=='True' and r['gene'] in ends]
a=fasta('../../P237/all.fa')
assert len(x)==24 and all(r['ok']=='True' for r in x) and fasta('../test.fa')=={r['gene']:a[r['gene']] for r in x}
p=next(iter(fasta('../../../literature/P236/P22307.fasta').values()))
assert fasta('../pilot.fa')=={'P22307':p,'reverse':p[::-1]} and [t[3] for t in domains('pilot.dom')]==['P22307']
hits={t[3] for t in domains('test.dom') if int(t[17])>ends[t[3]] and int(t[16])-int(t[15])+1>=.7*int(t[2])}
assert hits=={r['gene'] for r in csv.DictReader(open('../check.tsv'),delimiter='\t') if r['match']=='True'}
print(Counter((r['original'],r['pfam'],r['gene'] in hits) for r in x))
z=[r for r in x if r['original']=='False' and r['pfam']=='HxlR,SCP2']
for k in ['family','order']:
    for v in sorted(set(r[k] for r in z)):
        vals=[r['gene'] in hits for r in z if r[k]!=v]
        print(k,v,sum(vals),len(vals))
