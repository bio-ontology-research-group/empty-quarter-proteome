import gzip,csv,re,sys,Bio
from Bio import SeqIO
from collections import Counter
print(sys.version,Bio.__version__)
def hits(file):return {x.split()[0] for x in open(file) if not x.startswith('#')}
assert hits('pilot.dom')=={'pilot','2HY5_1','2HY5_2'}
def states(s):return re.sub('[a-z.]','',str(s))
p={r.id:states(r.seq)[76] for r in SeqIO.parse('pilot.afa','fasta')}
print(p)
assert p['2HY5_1']=='C' and p['2HY5_2']=='D'
def flank(i,k):
 c,n=i.rsplit('_',1)
 return c+'_'+str(int(n)+k)
def context(i,genes,stable,ga):
 a={flank(i,k) for k in [-1,1]}
 if not a<=genes:return 'edge'
 if a&stable:return 'adj'
 return 'unknown' if a&ga else 'iso'
assert [context('x_'+str(k),{'x_'+str(j) for j in range(1,6)},{'x_3'},set()) for k in (1,2,3)]==['edge','adj','iso']
f='../P182/'
s={x['gene']:(x['genome'],x['order']) for x in csv.DictReader(open(f+'sites.tsv'),delimiter='\t')}
ga=hits(f+'pool.dom')
wanted={flank(i,k) for i in s for k in (-1,0,1)}
genes=set()
for line in gzip.open(f+'members.gz','rt'):
 if line.startswith('>'):
  i=line[1:].split()[0]
  if i in wanted:genes.add(i)
assert genes>=s.keys()
ctx={i:context(i,genes,s.keys(),ga) for i in s}
pairs=[(i,flank(i,1)) for i in s if flank(i,1) in s]
print(Counter(ctx.values()),len(pairs))
def group(c):return {s[i] for i in s if ctx[i]==c}
both=group('adj')&group('iso')
print(len(group('adj')),len(both),Counter(o for g,o in both))
open('contexts.tsv','w').writelines(f'{i}\t{x}\n' for i,x in sorted(ctx.items()))
assert len({o for g,o in both if o!='o__'})<6
d={x['gene']:x['aa'] for x in csv.DictReader(open(f+'sites.tsv'),delimiter='\t')}
with open('pairs.tsv','w') as out:
 for i,j in sorted(pairs):print(i,j,*s[i],ctx[i],ctx[j],d[i],d[j],sep='\t',file=out)
print(Counter((d[i]=='C')+(d[j]=='C') for i,j in pairs))
