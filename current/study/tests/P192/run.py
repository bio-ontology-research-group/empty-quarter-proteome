from pilot import *
import Bio,sys,csv,gzip,subprocess,re,numpy as np
from collections import defaultdict,Counter
from pathlib import Path
print(sys.version,Bio.__version__,np.__version__)
p=Path('../../../analysis/sorting_draft/inputs')
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open(p/'taxonomy_r232.tsv'),delimiter='\t')}
skip=set((p/'excl_pass90.txt').read_text().splitlines())
f=gzip.open('members.gz','rt')
assert next(f).strip()[1:]==open('ids').read().strip()
rs=list(SeqIO.parse(f,'fasta'))
assert len(rs)==77 and {r.id.split('::')[0] for r in rs}==set(open('../P037/carriers').read().split())
q={r.id:str(r.seq).rstrip('*') for r in rs if 'partial=00;' in r.description and re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]{136,204}',str(r.seq).rstrip('*'))}
print('eligible',len(q))
with open('in.fa','w') as out:
 print('>reference',ref,sep='\n',file=out)
 for i,s in q.items():print('>'+i,s,sep='\n',file=out)
subprocess.run(['mafft','--auto','in.fa'],stdout=open('out.fa','w'),stderr=open('mafft.log','w'),check=True)
aa={r.id:str(r.seq) for r in SeqIO.parse('out.fa','fasta')}
data=defaultdict(list)
with open('results.tsv','w') as out:
 print('gene','order','pass90','coverage','residues','used',sep='\t',file=out)
 for i,s in q.items():
  g=i.split('::')[0];o=tax[g];m=mapping(s)
  a=b=0;z={}
  for x,y in zip(aa['reference'],aa[i]):
   a+=x!='-';b+=y!='-'
   if '-' not in (x,y):z[a]=b-1
  t=''.join(s[m[k]] if k in m and m[k]==z.get(k) else '-' for k in sites)
  ok=min(len(m),len(z))>=136 and '-' not in t[:2] and t[2:].count('-')<=2 and o!='o__'
  print(i,o,int(g not in skip),min(len(m),len(z)),t,int(ok),sep='\t',file=out)
  if ok:
   x,y,*u=[int(c in 'ST') for c in t if c!='-']
   data[o,g].append([x*y,(x+y)/2,np.mean(u),(x+y)/2-np.mean(u)])
rng=np.random.default_rng(192)
for drop in [False,True]:
 d=defaultdict(list)
 for (o,g),rows in data.items():
  if not drop or g not in skip:d[o].append(np.mean(rows,axis=0))
 v=np.array([np.mean(d[k],axis=0) for k in sorted(d)])
 print('pass90 filter',drop,len(d),sum(map(len,d.values())))
 for k,x in zip(sorted(d),v):print(k,len(d[k]),x)
 if len(v)<6:continue
 for w in (v,v[::2],v[1::2]):
  print(len(w),w.mean(axis=0),np.quantile(rng.choice(w,(10000,len(w))).mean(axis=1),[.025,.975],axis=0))
