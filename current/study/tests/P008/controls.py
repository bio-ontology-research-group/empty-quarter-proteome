from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqUtils.ProtParamData import kd
import re,math,collections
targets={}
for line in open('retained.tsv'):
 f,k,m,name=line.rstrip('\n').split('\t')
 g=re.fullmatch(r'uncultured ([A-Z][a-z]+) sp\.',name)
 if g and f.endswith('936860_23'):targets[k]=g[1]
assert len(targets)==17 and len(set(targets.values()))==12
exclude={l.split()[1] for l in open('ng.tsv')}
def genome(k):return k.split(':')[0]
def contig(k):return k.rsplit('_',1)[0]
gs=set(map(genome,targets))
data=collections.defaultdict(dict)
from pathlib import Path
valid={k for k,s in SimpleFastaParser(open('ng.fa'))}
for h,s in (row for g in gs for row in SimpleFastaParser(open(Path('../../../analysis/revision/discovery/raw/mags')/(g+'.faa')))):
 k=h.split()[0]
 if k in valid:
  s=s.removesuffix('*')
  a=sum(kd[i] for i in s)/len(s);b=s.count('G')/len(s)
  data[genome(k)][k]=(len(s),float(h.split('gc_cont=')[1].split(';')[0]),a,b,a<=-1 and b>=.06)
print('target genus class broad strict')
for k,g in sorted(targets.items()):
 genes=data[genome(k)]
 l,c,a,b,z=genes[k]
 u=v=0
 for t,(L,C,A,B,Z) in genes.items():
  if t in exclude or z!=Z or math.hypot(math.log(l/L)/.2,(c-C)/.04)>1.5:continue
  u+=1
  v+=int(contig(k)!=contig(t) and abs(a-A)<=.3 and abs(b-B)<=.03)
 print(k,g,int(z),u,v)
