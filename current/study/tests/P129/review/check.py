from Bio import Align,SeqIO
from Bio.Align import substitution_matrices
from Bio.SeqUtils import seq1
import csv, subprocess, collections, ast
p='../../P043/'
f='../../../literature/P043/structures/1W7D.pdb'
ref=''.join(seq1(s[17:20]) for s in open(f) if s.startswith('ATOM') and s[12:16]==' CA ')[:137]
assert ref.startswith('ETGDIVETATGA') and ref[117:119]=='DV'
a=Align.PairwiseAligner(mode='local',open_gap_score=-11,extend_gap_score=-1,substitution_matrix=substitution_matrices.load('BLOSUM62'))
def local(x,y):
 m=dict(zip(*a.align(x,y)[0].indices))
 return tuple(int(m.get(i,-1)) for i in [117,118])
def profile(y):
 z=subprocess.check_output(['hmmalign',p+'fas.hmm','-'],input='>x\n'+ref+'\n>y\n'+y+'\n',text=True)
 def row(t):return ''.join(s.split()[-1] for s in z.splitlines() if s.startswith(t+' '))
 def mapping(q):
  n=-1
  for c in q:
   if c.isalpha():n+=1
   yield n if c.isalpha() else -1
 m=dict(zip(mapping(row('x')),mapping(row('y'))))
 return m[117],m[118]
masked=ref[:117]+'XX'+ref[119:]
for y in [ref,ref[:117]+'AA'+ref[119:]]:
 assert profile(y)==local(masked,y)==(117,118)
seq={r.id:str(r.seq) for r in SeqIO.parse(p+'all.fa','fasta')}
calls={r['id']:r for r in csv.DictReader(open(p+'calls.tsv'),delimiter='\t') if r['complete']=='1'}
pick={}
for i in sorted(calls,key=lambda i:(-float(calls[i]['quality']),i)):
 pick.setdefault(calls[i]['order'],i)
ids=[pick[o] for o in sorted(pick)]
results={}
for i in calls:
 y=seq[i]
 h=profile(y)
 m=local(masked,y)
 u=local(ref,y)
 ok=h==m and h[0]>=0 and h[1]==h[0]+1
 results[i]=(h,m,u,y[h[0]:h[1]+1] if ok else '?')
for sub in [ids[::2],ids[1::2],ids,calls]:
 print(len(sub),collections.Counter(results[i][-1] for i in sub))
rows=list(csv.DictReader(open('../sites.tsv'),delimiter='\t'))
assert len(rows)==len(results)==len(set(r['id'] for r in rows))
for r in rows:
 i=r['id']
 assert int(r['pick'])==(i in ids)
 assert int(r['group'])==(ids.index(i)%2 if i in ids else 2)
 h,m,u,t=results[i]
 assert [ast.literal_eval(r[k]) for k in ('hmm','masked','unmasked')]==[h,m,u]
 assert int(r['confirmed'])==(t in ('DI','DV')) and int(r['unknown'])==(t=='?')
print('all rows match')
domains={s.split()[0]:tuple(map(int,s.split()[17:19])) for s in open(p+'allga.dom') if not s.startswith('#')}
for r in rows:
 i=r['id']
 y=seq[i]
 l,b=domains[i]
 k,j=results[i][2]
 assert int(r['plainHit'])==(k>=0 and j==k+1 and y[k:j+1] in ('DI','DV'))
 assert int(r['anywhere'])==any(t in y for t in ('DI','DV'))
 d=y[l-1:b]
 assert float(r['background'])==(d.count('DI')+d.count('DV'))/(b-l)
for sub in [ids,calls]:
 print('plain, anywhere, mean domain fraction',*[sum(float(r[k]) for r in rows if r['id'] in sub)/(len(sub) if k=='background' else 1) for k in ('plainHit','anywhere','background')])
