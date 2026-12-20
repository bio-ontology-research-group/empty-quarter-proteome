import gzip,csv,collections
seq={}
for rec in gzip.open('../P043/members.gz','rt').read().split('>'):
 if 'partial=00' in rec:
  h,*s=rec.splitlines()
  seq[h.split()[0]]=''.join(s).rstrip('*')
tab={r['id']:r for r in csv.DictReader(open('lengths.tsv'),delimiter='\t')}
assert seq.keys()==tab.keys() and len(seq)==169
for mode in ['ga','low']:
 ends={}
 for line in open('../P043/all'+mode+'.dom'):
  if line.startswith('#'):continue
  i,*a=line.split()
  if i not in seq:continue
  assert i not in ends
  tail=seq[i][int(a[17]):]
  ends[i]=len(tail)
  assert len(tail)==int(tab[i]['after'])
 assert len(ends)==169
 print(mode,collections.Counter(ends.values()))
