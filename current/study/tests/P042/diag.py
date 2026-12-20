exec(open('score.py').read().split('pilot=list')[0].replace('if pp[i][j] in \'89*\' and s[j].isupper()', "if True").replace('(s[j],sum','(s[j],pp[i][j],sum').split(' for s in SeqIO.parse(fn')[0]+' return maps\n')
rows=[r for r in csv.DictReader(open('calls.tsv'),delimiter='\t') if r['rev']=='0']
seq={s.id:str(s.seq) for s in SeqIO.parse('all.fa','fasta') if not s.id.startswith('rev')}
a,b=score({s.id:str(s.seq) for s in SeqIO.parse('all.fa','fasta') if not s.id.startswith('rev')},'forward')
with open('joint.fa','w') as f:
 for s in SeqIO.parse('refs.fa','fasta'):
  if s.id!='3PL1':print('>'+s.id,s.seq,sep='\n',file=f)
 for i,s in seq.items():print('>'+i,s,sep='\n',file=f)
with open('joint.aln','w') as f:subprocess.run(['mafft','--thread','1','--localpair','--maxiterate','1000','joint.fa'],stdout=f,stderr=open('mafft.log','w'),check=True)
al={s.id:str(s.seq) for s in SeqIO.parse('joint.aln','fasta')}
def cols(p,ns):return [[j for j,x in enumerate(al[p]) if x!='-'][n-1] for n in ns]
ix=cols('5HA8',[10,75,108])
print(ix,cols('1NF9',[38,122,155]))
for group in ['pick','complete','all']:
 ids=[r['id'] for r in rows if r.get(group,'1')=='1']
 for k,j in enumerate(ix):
  c=Counter()
  for i in ids:
   x,p,n=a[i][k];y,q,m=b[i][k]
   ok=x==y and n==m and p in '89*' and q in '89*' and x.isupper()
   c[x if ok else '?',al[i][j],n==len(al[i][:j+1].replace('-',''))]+=1
  print(group,k,c)
print(Counter(al[i][ix[1]-5:ix[1]+6] for i in ids).most_common(10))
for group in ['pick','complete','all']:
 ids=[r['id'] for r in rows if r.get(group,'1')=='1']
 print(group,Counter(al[i][ix[1]:ix[1]+3] for i in ids),Counter(tuple(k-5 for k,x in enumerate(al[i][ix[1]-5:ix[1]+6]) if x=='K') for i in ids))
