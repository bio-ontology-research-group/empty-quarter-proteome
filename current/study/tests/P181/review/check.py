import csv, gzip, subprocess, collections
from Bio import SeqIO
def load(path):return csv.DictReader(open('../../'+path),delimiter='\t')
seq=SeqIO.to_dict(SeqIO.parse(gzip.open('../../P178/members.gz','rt'),'fasta'))
def aa(i):return str(seq[i].seq).removesuffix('*')
def matches(path):
 h=collections.defaultdict(list)
 for l in open(path):
  if l.startswith('#'):continue
  t=l.split(); assert not t[0].startswith('rev')
  h[t[0]].append((int(t[16])-int(t[15])+1,int(t[20])-int(t[19])+1))
 return h
def compute(keys):
 with open('test.fa','w') as f:
  for i in keys:print('>'+i,aa(i),'>rev'+i,aa(i)[::-1],sep='\n',file=f)
 subprocess.run(['hmmsearch','--cut_ga','--cpu','1','--domtblout','test.dom','../../P059/rh.hmm','test.fa'],stdout=subprocess.DEVNULL,check=True)
 return matches('test.dom')
pilot=next(load('P060/results.tsv'))['b']
assert len(compute([pilot])[pilot])==2
h=compute(seq)
prev=matches('../../P061/all.dom')
common=[s.id for s in SeqIO.parse('../../P061/all.fa','fasta') if not s.id.startswith('rev')]
assert all(h[i]==prev[i] for i in common)
print('Archive coverage',len(common),len(seq))
w=collections.defaultdict(dict)
for r in load('P059/loci'):
 assert int(r['index'])==int(r['offset'])+int(r['focal_index'])
 w[r['genome'],r['contig'],r['focal_index']][int(r['offset'])]=r
pairs={r['id']:r for r in load('P180/pairs.tsv') if r['group']=='short'}
def valid(r):
 i=r['gene'];s=seq[i].description.split()
 assert (r['start'],r['end'],r['strand'])==(s[2],s[4],'+' if s[6]=='1' else '-')
 return 'partial=00' in s[8] and not set(aa(i))-set('ACDEFGHIKLMNPQRSTVWY')
counts=collections.defaultdict(list)
for z in w.values():
 p=pairs.get(z[0]['gene'])
 if not p:continue
 m=1 if z[0]['strand']=='-' else -1
 assert z[m]['gene']==p['b']
 f={k:v for k,v in z.items() if k not in [0,m]}
 full=len(f)==9 and all(map(valid,f.values()))
 a=c=False
 for k,r in f.items():
  i=r['gene'];d=h[i]
  counts['genes'].append(i)
  if i in common:counts['prev'].append(i)
  if full:counts['allFull'].append(i)
  if not d:continue
  a=True
  n=len(aa(i))
  ok=valid(r) and 80<=n<=160 and len(d)==1 and d[0][0]>=70 and d[0][1]>=.7*n and r['pfam'] in ['-','Rhodanese'] and not (k==2*m and z[m]['strand']==r['strand'])
  c |= ok
  print(full,p['order'],k,i,n,d,r['pfam'],ok)
 for label,flag in [('total',True),('full',full),('hit',a),('fullhit',full and a),('candidate',c),('fullcandidate',full and c)]:
  if flag:counts[label].append(p['order'])
for k,v in counts.items():print(k,len(v),len(set(v)),collections.Counter(v) if k not in ['prev','genes','allFull'] else '')
