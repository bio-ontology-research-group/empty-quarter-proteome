from Bio import SeqIO
import Bio,sys,pandas as pd,gzip,subprocess,re
from collections import defaultdict
print(sys.version,Bio.__version__,pd.__version__)
I='../../../analysis/sorting_draft/inputs/'
tax=pd.read_table(I+'taxonomy_r232.tsv',index_col=0).iloc[:,-1].str.split(';')
bad=set(open(I+'excl_pass90.txt').read().split())
raw={s.id:s for s in SeqIO.parse(gzip.open('../P059/members.gz','rt'),'fasta')}
def search(ids,name):
 with open(name+'.fa','w') as w:
  for i in ids:
   s=str(raw[i].seq).rstrip('*')
   print('>'+i,s,'>rev'+i,s[::-1],sep='\n',file=w)
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',name+'.dom','../P059/rh.hmm',name+'.fa'],stdout=subprocess.DEVNULL,check=True)
 h=defaultdict(list)
 for x in open(name+'.dom'):
  if x.startswith('#'):continue
  t=x.split();h[t[0]].append((int(t[19]),int(t[20]),int(t[16])-int(t[15])+1))
 print(name,len(h),sum(i.startswith('rev') for i in h))
 return h
def pair(a):
 a=sorted(a)
 return len(a)==2 and a[0][1]<a[1][0] and min(x[2] for x in a)>=70
i=pd.read_table('../P060/results.tsv').b.iloc[0]
p=search([i],'pilot')
assert pair(p[i]) and not p['rev'+i]
h=search(raw,'all')
l=pd.read_table('../P059/loci',keep_default_na=False)
n=l[l.offset==0].genome.value_counts()
assert n.sum()==705 and len(n)==682
out=[]
for (g,c,k),a in l.groupby(['genome','contig','focal_index']):
 w=a[a.offset.abs()<=2].set_index('offset')
 z=w.loc[0];d=-1 if z.strand=='+' else 1
 f,u=tax[g][4:6]
 status='ambiguous'
 if n[g]>1:status='multiple'
 elif g in bad or min(len(f),len(u))<=3:status='excluded'
 elif len(w)<5 or any('partial=00' not in raw[i].description or set(str(raw[i].seq).rstrip('*'))-set('ACDEFGHIKLMNPQRSTVWY') for i in w.gene):status='incomplete'
 else:
  b=w.loc[d]
  fl=w.drop(0)
  if 'Lactamase_B' in b.pfam and pair(h[b.gene]):status='positive'
  elif b.pfam not in ('','-') and not re.search('lactamase|rhodanese',' '.join(fl.pfam),re.I) and not any(h[i] for i in fl.gene):status='negative'
 out.append([g,z.gene,f,u,status])
a=pd.DataFrame(out,columns='genome anchor family genus status'.split())
a.to_csv('counts.tsv',sep='\t',index=False)
print(a.status.value_counts())
t=a.groupby(['family','genus']).status.agg(set)
b=t[t.map(lambda x:{'positive','negative'}<=x)]
print(len(b),b.index.get_level_values(0).nunique(),b)
