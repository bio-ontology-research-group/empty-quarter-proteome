import csv,gzip,collections
def rows(file):
    return csv.DictReader(open(file),delimiter='\t')
targets={}
for r in rows('tests/P059/loci'):
    if r['product']=='Peroxiredoxin' and 'DsrE' in r['desc']:
        targets[r['gene']]=r
sites={r['gene']:r for r in rows('tests/P182/sites.tsv')}
seqs={}
for line in gzip.open('tests/P178/members.gz','rt'):
    if line.startswith('>'):
        name=line[1:].split()[0]
        if name in targets:
            assert name not in seqs
            seqs[name]=''
            targets[name]['complete']='partial=00;' in line
    elif name in targets:
        seqs[name]+=line.strip()
assert seqs.keys()==targets.keys()
print(len(targets),len(set(r['family'] for r in targets.values())),len(set(seqs.values())))
def hits(s):
    return [i+1 for i,c in enumerate(s) if i>=7 and c=='C' and s[i-7]=='P' and s[i-3] in 'TS']
for g,r in sorted(targets.items()):
    s=seqs[g].removesuffix('*')
    assert set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
    assert (int(r['end'])-int(r['start'])+1)//3 in [len(s),len(s)+1]
    a=sites.get(g)
    if a:
        i=int(a['site'])
        assert len(s)==int(a['length']) and s[i-1]==a['aa']=='C'
    print(g,r['complete'],len(s),hits(s),hits(s[::-1]),a and (a['order'],i,s[i-8:i]))
