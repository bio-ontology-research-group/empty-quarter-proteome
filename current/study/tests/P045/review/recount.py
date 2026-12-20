# Execute from tests/P045
from collections import Counter, defaultdict
import gzip
focal={g for b,g in map(str.split,open('ids'))}
hit={g for q,g,b,n,*coords in map(str.split,open('hits.tsv')) if float(b)>=40 and int(n)>=50 and max(map(int,coords))<=90}
def motif(s):
    out=set()
    for i in range(len(s)-24):
        a,b,c,d=[s[i+j] for j in (0,3,21,24)]
        if a+b+c+d=='CCCC':out.add('four')
        if a=='C' and b in 'ST' and c in 'CST' and d=='A':out.add('exact' if b+c=='TC' else 'broad')
    return ','.join(sorted(out)) or '-'
groups=defaultdict(list)
records={}
with gzip.open('members.gz','rt') as f:
    for line in f:
        assert line.startswith('>')
        s=next(f).strip()
        g=line.split()[0][1:]
        if g not in focal|hit:continue
        assert g not in records
        good='partial=00;' in line and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
        records[g]=(g in focal,g in hit,good,motif(s),motif(s[max(90,len(s)-65):]),motif(s[::-1]),len(s))
        groups[g.split('::')[0]].append(g)
assert set(records)==focal|hit
print(len(focal),len(hit),len(groups))
print(Counter(v[:5] for v in records.values()))
print('reverse focal',Counter(records[g][5] for g in focal))
print('reverse hits',Counter(records[g][5] for g in hit))
print('pairs',Counter((len(focal.intersection(gs)),len([g for g in gs if records[g][2] and g in focal&hit]),len([g for g in gs if records[g][2] and g in hit-focal])) for gs in groups.values()))
for g in sorted(hit-focal):print(g,records[g])
print('focal length',Counter(records[g][-1] for g in focal))
for requirelen in (False,True):
    pairs=Counter()
    for gs in groups.values():
        m=focal.intersection(gs)
        if len(m)!=1:continue
        row=records[next(iter(m))]
        if not row[2] or row[4]=='-' or requirelen and not 110<=row[-1]<=190:continue
        pairs[tuple(sorted(records[g][4] for g in gs if g in hit and records[g][2]))]+=1
    print(requirelen,pairs)
import csv
rows={r['gene']:r for r in csv.DictReader(open('calls.tsv'),delimiter='\t')}
assert set(rows)==set(records)
for g,v in records.items():
    r=rows[g]
    assert (r['allsite'],r['site'])==tuple('other' if a=='-' else a for a in v[3:5])
print(Counter((rows[g]['family'],rows[g]['flagged'],records[g][4]) for gs in groups.values() if len(focal.intersection(gs))==1 and records[next(iter(focal.intersection(gs)))][4]=='four' for g in gs if g in hit and records[g][2]))
