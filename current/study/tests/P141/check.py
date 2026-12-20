from Bio import AlignIO,SeqIO
import csv,gzip,collections,math
def table(fn):return list(csv.DictReader(open(fn),delimiter='\t'))
seq={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(gzip.open('../P036/members.gz','rt'),'fasta') if 'partial=00' in r.description}
calls={r['id']:r for r in table('../P036/calls.tsv') if r['rev']=='0'}
main=table('pairs.tsv');extra=table('extra.tsv')
assert {r['gene'] for r in main}=={i for i,r in calls.items() if r['pick']=='1'}
assert {r['gene'] for r in extra}=={r['gene'] for r in table('../P139/selected.tsv') if r['subset']=='base' and r['pick']=='0'}
ids={r['gene'] for r in main+extra};assert len(ids)==119
for fn in ['../P036/allex.sto','all.sto']:
 al=AlignIO.read(fn,'stockholm');cols=[j for j,x in enumerate(al.column_annotations['reference_annotation']) if x=='x']
 ix=cols[73];hits=collections.defaultdict(list);q=collections.defaultdict(list)
 for r in al:
  i,start=r.id.rsplit('/',1)
  if i not in ids:continue
  s=str(r.seq).upper().replace('-','');start=int(start)-1
  assert seq[i][start:start+len(s)]==s
  assert r.letter_annotations['posterior_probability'][ix] in '89*'
  off=start+len(str(r.seq[:ix]).replace('-',''))
  assert seq[i][off]==r.seq[ix]
  hits[i].append(off);q[calls[i]['order']].append(s.count('S')/len(s)) if calls[i]['pick']=='1' else None
 count=collections.Counter()
 for r in main+extra:
  i=r['gene'];a,b=sorted(hits[i]);pair=seq[i][a]+seq[i][b]
  assert pair==r['pair']
  if 'family' in r:
   assert r['family']==calls[i]['label'] and [a+1,b+1]==[int(r[k]) for k in ('first','second')]
  count[r.get('family','extra'),pair]+=1
  if r.get('signature')=='EE': print('exception',pair,calls[i]['sites'])
 assert len(q)==41 and all(len(v)==4 for v in q.values())
 print(fn,count,sum(map(math.prod,q.values()))/41)
