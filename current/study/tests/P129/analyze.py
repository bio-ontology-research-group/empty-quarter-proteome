import csv,subprocess,io
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
def fasta(f):return {r.id:str(r.seq) for r in SeqIO.parse(f,'fasta')}
ref=fasta('../P043/pilot.fa')['1W7D']
assert ref[117:119]=='DV'
a=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
def pair(s,r=ref[:117]+'XX'+ref[119:]):
 x=a.align(r,s)[0]
 return tuple(int(x.indices[1,i]) if i>=0 else -1 for i in x.inverse_indices[0][117:119])
def align(t):
 raw=subprocess.check_output(['hmmalign','--outformat','afa','../P043/fas.hmm','-'],input='>fdp\n'+ref+'\n'+''.join('>'+i+'\n'+s+'\n' for i,s in t.items()),text=True)
 z=fasta(io.StringIO(raw))
 cols=[j for j,c in enumerate(z['fdp']) if c.isalpha()][117:119]
 assert all(z['fdp'][j].isupper() for j in cols)
 return {i:tuple(sum(c.isalpha() for c in s[:j]) if s[j].isalpha() else -1 for j in cols) for i,s in z.items()}
toy={'self':ref,'control':ref[:117]+'AA'+ref[119:]}
assert all(x==(117,118) for x in [*align(toy).values(),*map(pair,toy.values())])
def hit(s):return s in ('DI','DV')
assert not hit(toy['control'][117:119]) and hit(ref[117:119])
print('pilot passed')
calls={r['id']:r for r in csv.DictReader(open('../P043/calls.tsv'),delimiter='\t') if int(r['complete'])}
seq=fasta('../P043/all.fa')
dom={l.split()[0]:list(map(int,l.split()[17:19])) for l in open('../P043/allga.dom') if not l.startswith('#')}
orders=sorted(set(r['order'] for r in calls.values()))
out=open('sites.tsv','w');w=csv.writer(out,delimiter='\t')
w.writerow('id order pick group hmm masked unmasked motif confirmed unknown plainHit anywhere background'.split())
rows=[]
for g in range(3):
 t={i:seq[i] for i,r in calls.items() if (orders.index(r['order'])%2 if int(r['pick']) else 2)==g}
 z=align(t)
 for i,s in t.items():
  h,m,u=z[i],pair(s),pair(s,ref)
  def site(p):return s[p[0]:p[1]+1] if p[0]>=0 and p[0]+1==p[1] else '-'
  l,b=dom[i];d=s[l-1:b]
  ok=m==h and site(h)!='-'
  v=[int(ok and hit(site(h))),int(not ok),int(hit(site(u))),int('DI' in s or 'DV' in s),sum(hit(d[j:j+2]) for j in range(len(d)-1))/(len(d)-1)]
  w.writerow([i,calls[i]['order'],calls[i]['pick'],g,h,m,u,site(h),*v])
  rows.append((g,v))
 def report(t):
  print(len(t),*[sum(x) for x in zip(*t)])
 report([v for k,v in rows if k==g])
 if g==1:
  report([v for k,v in rows])
  print(set(sum(x[0] for _,x in rows)-v[0] for k,v in rows))
report([v for k,v in rows])
