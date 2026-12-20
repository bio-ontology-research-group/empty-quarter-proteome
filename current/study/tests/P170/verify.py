import gzip,csv,re,collections
from Bio import pairwise2,SeqIO
from Bio.Align import substitution_matrices
from Bio.SeqUtils import seq1
mat=dict(substitution_matrices.load('BLOSUM62'))
refs=[]
for p,c in [('P047/1N5W','A'),('P168/external/7DQX','C')]:
 lines=open('../../literature/'+p+'.pdb').readlines()
 s=seq1(''.join(l[19:70].replace(' ','').strip() for l in lines if l.startswith('SEQRES') and l[11]==c))
 ix={int(l[22:26])-1 for l in lines if l.startswith('LINK') and l[21]==c and l[42:46].strip().startswith('FE') and l[17:20]=='CYS'}
 assert len(ix)==8 and all(s[i]=='C' for i in ix)
 refs.append(''.join('X' if i in ix else x for i,x in enumerate(s)))
def call(t):
 maps=[]
 for s in refs:
  a,b,*_=pairwise2.align.globalds(s,t,mat,-11,-1,one_alignment_only=True)[0]
  if sum(x==y for x,y in zip(a,b))<len(s)/4:return (0,0)
  maps.append([len(b[:i].replace('-','')) if b[i]!='-' else -1 for i,x in enumerate(a) if x=='X'])
 if maps[0]!=maps[1] or -1 in maps[0]:return (0,0)
 return (1,int(all(t[i]=='C' for i in maps[0])))
def valid(f):
 for r in SeqIO.parse(gzip.open(f,'rt'),'fasta'):
  if 'partial=00' in r.description and re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',str(r.seq)):yield r.id,str(r.seq)
old=dict(valid('../P047/members.gz'))
new={k:v for k,v in valid('members.gz') if 120<=len(v)<=250}
families=set(open('both').read().split())
pool=collections.defaultdict(list)
for l in gzip.open('members.gz','rt'):
 if l.startswith('>'):
  k=l[1:].split()[0]
  if '#' not in l:use=k in families
  elif use and k in new:pool[k.split('::')[0]].append(k)
def read(p):return list(csv.DictReader(open(p),delimiter='\t'))
l=read('../P047/loci')
n=collections.Counter(r['genome'] for r in l if r['offset']=='0')
by={(r['genome'],r['contig'],int(r['index']),r['strand']):r for r in l}
targets={}
for r in l:
 g,c,i,s=r['genome'],r['contig'],int(r['index']),r['strand']
 if r['offset']!='0' or n[g]!=1 or r['gene'] not in old:continue
 step=1 if s=='+' else -1
 d=by.get((g,c,i+step,s));u=by.get((g,c,i-step,s))
 if d and 'Ald_Xan_dh_C' in d['pfam'] and len(old.get(d['gene'],''))>=600 and u and u['gene'] in new:
  k=u['gene']
  near={g+'::'+c+'_'+str(j) for j in range(i-10,i+11)}
  targets[k]=min(sorted(set(pool[g])-near),key=lambda z:abs(len(new[k])-len(new[z])),default='')
data=read('sites.tsv')
assert targets=={r['upstream']:r['ctrl'] for r in data}
for key,labels in [('upstream',['mapped','hit']),('ctrl',['ctrlMapped','ctrlHit'])]:
 counts=collections.Counter()
 for r in data:
  if r[key]:
   z=call(new[r[key]])
   counts[z]+=1
   if z!=tuple(int(r[x]) for x in labels):print('tie check',r[key],z,[r[x] for x in labels])
 print(key,counts)
