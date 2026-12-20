import gzip,csv,collections
from Bio.SeqIO.FastaIO import SimpleFastaParser
p='tests/P036/'
F=open(p+'ids').read().split()
G={r['gene']:(F.index(r['family']),r['canonical_gtdb_r232_classification'].split(';')[3]) for r in csv.DictReader(gzip.open('../analysis/revision/profiles/results/joint_member_evidence.tsv.gz','rt'),delimiter='\t') if r['family'] in F}
S={h.split()[0]:s.rstrip('*') for h,s in SimpleFastaParser(gzip.open(p+'members.gz','rt')) if ';partial=00;' in h and not set(s.rstrip('*'))-set('ACDEFGHIKLMNPQRSTVWY')}
C=[r['id'] for r in csv.DictReader(open(p+'calls.tsv'),delimiter='\t') if r['rev']=='0' and r['pick']=='1']
T=next(i for i in S if i.endswith('369799_3'))
assert len(G)==791 and len(S)==754 and G[T]==(1,'o__JACMPN01')
assert len(set(G[i] for i in C))==82 and G[T][1] not in {G[i][1] for i in C}
for m in ['ex','mask']:
 A=collections.defaultdict(str);rf=''
 for l in open(p+'all'+m+'.sto'):
  if l.startswith('#=GC RF '):rf+=l.split()[-1]
  elif not l.startswith('#') and l.strip() and l.strip()!='//':
   k,s=l.split();A[k]+=s
 pos=[j for j,x in enumerate(rf) if x=='x']
 D=collections.defaultdict(list)
 for k,s in A.items():
  g,start=k.rsplit('/',1)
  if g in S:
   assert S[g][int(start)-1:].startswith(''.join(x for x in s if x.isalpha()).upper())
   D[g].append((int(start),''.join(s[j] for j in pos)))
 for g in S:D[g].sort();assert len(D[g])==2
 assert [g for g in S if G[g][0]==1 and all(t[50]=='E' for _,t in D[g])]==[T]
 assert [t[46:51] for _,t in D[T]]==['TSLPE']*2
 for k in range(2):
  def residues(g):return {(j,x) for j,x in enumerate(D[g][k][1],1) if x.isalpha() and not 47<=j<=51}
  R={g:residues(g) for g in C+[T]}
  for i in C+[T]:
   scores=[]
   for f in range(2):
    b={j:len(R[i]&R[j]) for j in C if G[j][1]!=G[i][1] and G[j][0]==f}
    scores.append(max(b.values()))
    for j in b:
     if b[j]==scores[-1]:assert len(set(dict(R[i]))&set(dict(R[j])))>=90
   assert scores[G[i][0]]>=scores[1-G[i][0]]+5
  print(m,k+1,len(C),scores)
  assert scores==[[34,72],[33,69]][k]
