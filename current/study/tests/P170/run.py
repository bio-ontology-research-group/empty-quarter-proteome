from Bio import Align
from Bio.SeqUtils import seq1
import csv,gzip,re,sys,collections
align=Align.PairwiseAligner(mode='global',substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
refs=[]
for file,ch,sites in [('P047/1N5W','A',[42,47,50,62,102,105,137,139]),('P168/external/7DQX','C',[42,47,50,62,101,104,137,139])]:
 s=seq1(''.join(''.join(l.split()[4:]) for l in open('../../literature/'+file+'.pdb') if l.startswith('SEQRES') and l.split()[2]==ch))
 assert all(s[i-1]=='C' for i in sites)
 refs.append((s,sites))
def score(t):
 maps=[];ids=[];spacing=False
 for s,sites in refs:
  q=''.join('X' if i in sites else c for i,c in enumerate(s,1))
  a=align.align(q,t)[0]
  ids.append(a.counts().identities/len(q))
  m=dict(zip(*a.indices))
  maps.append(tuple(int(m[i-1]) for i in sites))
  spacing |= bool(re.search('C'+''.join('.{%d}C'%(j-i-1) for i,j in zip(sites,sites[1:])),t))
 ok=min(ids)>=.25 and maps[0]==maps[1] and -1 not in maps[0]
 aa=''.join(t[i] for i in maps[0]) if ok else '?'
 return [int(ok),int(aa=='C'*8),int(spacing),aa,min(ids),str(maps)]
for s,sites in refs:
 x=score(s);y=score(s[::-1]);print(x,y,flush=True)
 assert x[1] and not y[0]
if len(sys.argv)==1:quit()
both=set(open('both').read().split())
seq={};family={};pool=collections.defaultdict(list)
for l in gzip.open('members.gz','rt'):
 if l.startswith('>'):
  k=l.split()[0][1:]
  if len(l.split())==1:f=k
  else:complete='partial=00' in l
 else:
  assert k not in seq
  seq[k]=l.strip() if complete and re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{120,250}',l.strip()) else ''
  family[k]=f
  if seq[k] and f in both:pool[k.split('::')[0]].append(k)
def rows(path):return csv.DictReader(open('../P047/'+path),delimiter='\t')
loci={r['gene']:r for r in rows('loci')}
w=csv.writer(open('sites.tsv','w'),delimiter='\t')
w.writerow('split order flagged middle upstream domains paired length mapped hit spacing residues identity positions reversed reverseSpacing ctrl ctrlMapped ctrlHit ctrlSpacing'.split())
loss=collections.Counter()
for i in [0,1]:
 for r in rows('diag%d.tsv'%i):
  if r['copies']!='1' or r['status']!='ok':continue
  m=r['middle'];p,j=m.rsplit('_',1);strand=loci[m]['strand']
  u=p+'_'+str(int(j)+(1 if strand=='-' else -1))
  if u not in loci or loci[u]['strand']!=strand:loss['context']+=1;continue
  if not seq[u]:loss['quality']+=1;continue
  assert family[u]==loci[u]['family']
  c=min((z for z in pool[m.split('::')[0]] if z.rsplit('_',1)[0]!=p or abs(int(z.rsplit('_',1)[1])-int(j))>10),key=lambda z:(abs(len(seq[u])-len(seq[z])),z),default=None)
  w.writerow([i,r['order'],r['flagged'],m,u,loci[u]['pfam'],int(family[u] in both),len(seq[u]),*score(seq[u]),*score(seq[u][::-1])[1:3],c,*(score(seq[c])[:3] if c else ['']*3)])
print(loss)
