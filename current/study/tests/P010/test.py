from collections import Counter
from statistics import mean
import subprocess,sys,Bio,io
from Bio.SeqIO.FastaIO import SimpleFastaParser as fasta
print(sys.version,Bio.__version__)
def restore(row,seq):
 it=iter(seq)
 result=''
 for c in row:
  if c=='.':continue
  if c=='-':result+='-'
  else:
   x=next(it)
   assert c.upper() in (x,'X')
   if c.isupper():result+=x
 assert next(it,None)==None
 return result
def score(row,sites,shift=0):
 return mean(row[(i+shift)%len(row)]=='G' for i in sites)
assert restore('aXX.b-C','AGGBC')=='GG-C'
assert score('GGAA',[0,1])==1 and score('GGAA',[0,1],2)==0
print('toy passed')
def align(d,a='!'):
 open('input.fa','w').write(''.join('>'+k+'\n'+s.replace(a,'X')+'\n' for k,s in d.items()))
 out=subprocess.check_output(['hmmalign','--outformat','A2M','pf.hmm','input.fa'],text=True)
 rows={k:restore(r,d[k]) for k,r in fasta(io.StringIO(out))}
 assert rows.keys()==d.keys() and all(len(r)==59 for r in rows.values())
 return rows
eq,ng=[dict(fasta(open(x+'.fa'))) for x in ('eq','ng')]
tax={x.split()[0]:x.strip().split('\t')[-1].split(';') for x in open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
copies=Counter(x.split()[1].split('::')[0] for x in open('../P008/map.tsv') if x.split()[0].endswith('936860_23'))
orders={}
for k in sorted(eq):
 g=k.split('::')[0]
 d,p,c,o=tax[g][:4]
 if d=='d__Bacteria' and len(o)>3 and copies[g]==1:orders.setdefault(o,(k,p))
train={k:eq[k] for k,p in orders.values() if p=='p__Actinomycetota'}
test={k:eq[k] for k,p in orders.values() if p!='p__Actinomycetota' and eq[k] not in train.values()}
ph={k:p for k,p in orders.values() if k in test}
print(len(train),len(test),Counter(ph.values()))
assert len(test)>=10 and len(set(ph.values()))>=4
tr=align(train)
base=align(test)
mask=align(test,'G')
cols=[Counter(col).most_common(1)[0] for col in zip(*tr.values())]
sites=[i for i,(a,n) in enumerate(cols) if a=='G' and n>=.8*len(tr)]
print('training states',[(i+1,cols[i][1]) for i in sites])
assert len(sites)>=3
occ=min(1-r.count('-')/59 for r in [*tr.values(),*base.values(),*mask.values()])
agree=mean((base[k][i]=='G')==(mask[k][i]=='G') for i in sites for k in test)
print('occupancy agreement',occ,agree)
print("disagreements by state",[(i+1,Counter((base[k][i],mask[k][i]) for k in test if (base[k][i]=="G")!=(mask[k][i]=="G"))) for i in sites])
print("ordinary and masked G counts",*[sum(d[k][i]=="G" for k in test for i in sites) for d in (base,mask)])
if occ<.9 or agree<.9:
 print("STOP unstable alignment")
 sys.exit(0)
with open('orders.tsv','w') as f:
 for o,(k,p) in orders.items():
  if k in train or k in test:print(o,p,k,tr.get(k,base.get(k)),mask.get(k,'train'),sep='\t',file=f)
for omit in ['none']+sorted(set(ph.values())):
 keys=[k for k in test if ph[k]!=omit]
 r,b,s=[mean(fn(k) for k in keys) for fn in (lambda k:score(mask[k],sites),lambda k:test[k].count('G')/len(test[k]),lambda k:score(mask[k],sites,29))]
 print(omit,r,b,s,r-b)
 assert r>=.75 and r-b>=.4 and (omit!='none' or r-s>=.4)
pairs=[]
used=set()
for i in sites:
 opts=[(abs(n-cols[i][1]),j,x) for j,(x,n) in enumerate(cols) if j not in used and x not in 'G-' and abs(n-cols[i][1])<=.1*len(train)]
 if opts:
  _,j,x=min(opts)
  used.add(j)
  pairs.append((i,j,x))
print('pairs',pairs)
others={x:align(test,x) for _,j,x in pairs}
if pairs:
 print('paired',mean(mask[k][i]=='G' for i,j,x in pairs for k in test),mean(others[x][k][j]==x for i,j,x in pairs for k in test))
 print('ordinary',mean(score(base[k],sites) for k in test),mean(base[k][j]==x for i,j,x in pairs for k in test))
cand=set(open('../P008/matched.ids').read().split())&ng.keys()
assert len(cand)==44
rows=align(ng)
with open('negev.tsv','w') as f:
 for k in sorted(cand):
  n=sum(rows[k][i]=='G' for i in sites)
  print(k,len(ng[k]),ng[k].count('G'),n,sep='\t',file=f)
data=[tuple(map(int,x.split()[1:])) for x in open('negev.tsv')]
print('alone, remaining',sum(100*n>=6*l for l,g,n in data),sum(100*(g-n)>=6*l for l,g,n in data))
