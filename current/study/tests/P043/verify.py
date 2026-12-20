import gzip,collections
raw={}
for record in gzip.open('members.gz','rt').read().split('>'):
 if ' # ' not in record:continue
 h,*seq=record.splitlines()
 raw[h.split()[0]]=('partial=00' in h,len(''.join(seq).rstrip('*')))
assert len(raw)==177
sizes=[n for c,n in raw.values() if c]
assert (len(sizes),min(sizes),max(sizes))==(169,157,227)
for mode in ('ga','low'):
 for sample,counts in [('all',collections.Counter(raw.keys())),('pilot',collections.Counter({'5NV6':4,'1W7D':1}))]:
  rows=[l.split() for l in open(sample+mode+'.dom') if not l.startswith('#')]
  assert collections.Counter(r[0] for r in rows)==counts
  if sample=='all':assert all(int(r[2])==raw[r[0]][1] for r in rows)
  widths=[int(r[18])-int(r[17])+1 for r in rows]
  print(sample,mode,len(rows),min(widths),max(widths))
  assert min(widths)>=80
