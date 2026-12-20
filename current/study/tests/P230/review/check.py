from pathlib import Path
from collections import Counter
import gzip, csv
from Bio import SeqIO
root=Path(__file__).resolve().parents[2]
p=root/'P046'
src=root.parents[1]/'analysis'
def indicator(s):
    return None if '-' in s else int('I' in s and 'V' in s)
assert list(map(indicator,['VI','VV','VA','V-']))==[1,0,0,None]
print('Synthetic checks passed')
with (src/'sorting_draft/inputs/taxonomy_r232.tsv').open() as f:
    order={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3][3:] for r in csv.DictReader(f,delimiter='\t')}
bad=set((src/'revision/flags/mag_exclusion_union.txt').read_text().split())
bins={g:b for b,g in map(str.split,(p/'ids').read_text().splitlines())}
counts=Counter(bins.values())
with gzip.open(p/'members.gz','rt') as f:
    records=SeqIO.to_dict(SeqIO.parse(f,'fasta'))
assert records.keys()==bins.keys()
aln=SeqIO.index(str(p/'all.aln'),'fasta')
rows=[]
for g,b in bins.items():
    if counts[b]!=1 or not order[b] or b in bad: continue
    rec=records[g]
    if 'partial=00' not in rec.description or set(str(rec.seq))-set('ACDEFGHIKLMNPQRSTVWY'): continue
    row=str(aln[g].seq).upper()
    assert row.replace('-','')==str(rec.seq)
    rows.append(row)
refs=[str(aln[k].seq).upper() for k in ('GilR','AknOx')]
assert len(set(map(len,rows+refs)))==1
def profile(col):
    return (len(col)-col.count('-'),col.count('V'),col.count('I'))
N,V,I=profile([s[524] for s in rows])
print('singletons',len(rows),'target occupied',N,'V',V,'I',I)
steps=Counter()
sites=[]
for j,col in enumerate(zip(*rows),1):
    if abs(j-525)<=10: continue
    steps['distant']+=1
    if any(s[j-1]=='-' for s in refs): continue
    steps['references']+=1
    n,v,i=profile(col)
    if 100*n<95*len(rows): continue
    steps['occupied']+=1
    if 10*max(abs(v*N-V*n),abs(i*N-I*n))<=n*N: sites.append(j)
print(steps,'matched',sites)
if len(sites)<5: print('STOP. Fewer than five control sites.')
