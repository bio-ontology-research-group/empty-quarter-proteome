import gzip,csv,collections
rows={r['gene']:r for r in csv.DictReader(open('calls.tsv'),delimiter='\t')}
hits=collections.Counter()
for part in gzip.open('members.gz','rt').read().split('>')[2:]:
 h,*lines=part.splitlines()
 a=rows.pop(h.split()[0])
 s=''.join(lines).strip('*')
 assert int(a['length'])==len(s)
 pos=[(i+1,g) for i,c in enumerate(s) if c=='C' for g in range(1,5) if s[i+g+1:i+g+3]=='CH']
 assert [j for j,g in pos if g==2]==[int(a['sites'][1:-1])]
 hits[tuple(g for j,g in pos)]+=1
 if len(pos)>1: print(h,pos)
assert not rows
print(hits)
