import gzip, re, csv
from collections import Counter
from pathlib import Path
base=Path(__file__).resolve().parents[2]
def rows(p):
    return {r['id']:r for r in csv.DictReader(open(base/p),delimiter='\t')}
meta=rows('P043/calls.tsv')
signals=rows('P116/results.tsv')
aa=set('ACDEFGHIKLMNPQRSTVWY')
seq={}
for line in gzip.open(base/'P043/members.gz','rt'):
    if line.startswith('>'):
        key=line.split()[0][1:]
        valid='partial=00' in line
    elif valid:
        seq[key]=seq.get(key,'')+line.strip()
seq={i:s.rstrip('*') for i,s in seq.items() if set(s.rstrip('*'))<=aa}
assert set(seq)=={i for i in meta if meta[i]['complete']=='1'}
spans={}
for line in open(base/'P043/allga.dom'):
    if line.startswith('#'): continue
    f=line.split()
    i=f[0]
    if i not in seq:continue
    assert len(seq[i])==int(f[2]) and i not in spans and f[4]=='PF02469.29'
    spans[i]=len(seq[i][:int(f[17])-1]),len(seq[i][int(f[18]):])
assert spans.keys()==seq.keys()
best={}
for i in sorted(seq,key=lambda i:(-float(meta[i]['quality']),i)):
    best.setdefault(meta[i]['order'],i)
assert set(best.values())=={i for i in meta if meta[i]['pick']=='1'}
for group in [list(best.values()),list(seq)]:
    print('n',len(group),'prefix >=19',sum(spans[i][0]>=19 for i in group))
    print('suffix lengths',sorted(Counter(spans[i][1] for i in group).items()))
    print('joint call, >=19, >=9',Counter((signals[i]['both'],spans[i][1]>=19,spans[i][1]>=9) for i in group))
    ratios=[sum(spans[i][1]>=9 for i in group if meta[i]['order']!=o)/sum(meta[i]['order']!=o for i in group) for o in best]
    print('largest fraction >=9 after dropping one order',max(ratios))
counts=Counter()
for record in (base/'P116/ref.fa').read_text().split('>')[1:]:
    h,s,t=record.splitlines()
    a,g,k,f=h.split('|')
    if g!='NEGATIVE' or k not in ('SP','LIPO') or len(s)<40 or set(s)-aa:continue
    sites={m.start()+3 for m in re.finditer('(?=[LVI][ASTVI][GSA]C)',s[:40])}
    if k=='SP':
        if not sites and 'C' in s[3:40]:counts['SP eligible '+f]+=1
    else:
        boundary=len(t)-len(t.lstrip('L'))
        counts['LIPO '+('boundary' if boundary in sites else 'elsewhere' if sites else 'absent')]+=1
print(counts)
