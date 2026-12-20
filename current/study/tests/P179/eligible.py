import pandas as pd,sys,gzip,Bio
from Bio import SeqIO
print(sys.version,pd.__version__,Bio.__version__)
l=pd.read_table('../P059/loci',keep_default_na=False)
tax=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1].str.split(';')
raw=SeqIO.to_dict(SeqIO.parse(gzip.open('../P178/members.gz','rt'),'fasta'))
ref=pd.read_table('../P059/pairs.tsv').query('complete')
mapped=pd.read_table('../P060/results.tsv').query("msite!='-' and tsite!='-'")
assert len(ref)==201 and len(mapped)==147
def alt(x):return bool(set(x.split(','))-{'HTH_20','HTH_5','Rhodanese','-','','NA'})
assert alt('TetR_N') and not alt('HTH_5,Rhodanese') and not alt('-')
out=[]
for (g,c,n),a in l.groupby(['genome','contig','focal_index']):
 w=a.set_index('offset')
 z=w.loc[0];k=-1 if z.strand=='+' else 1
 if k not in w.index or w.loc[k].pfam!='Lactamase_B,Rhodanese':continue
 b=w.loc[k]
 h=w.loc[2*k] if 2*k in w.index else None
 ok=h is not None
 if ok:
  for r in (h,b,z):
   s=raw[r.gene];p=s.description.split()
   assert (int(p[2]),int(p[4]),int(p[6]))==(r.start,r.end,1 if r.strand=='+' else -1)
   ok &= 'partial=00' in s.description and not set(str(s.seq).rstrip('*'))-set('ACDEFGHIKLMNPQRSTVWY')
 o,f=[x[3:] for x in tax[g][3:5]]
 out.append([g,z.gene,b.gene,h.pfam if h is not None else '',b.strand==z.strand,ok,o,f])
a=pd.DataFrame(out,columns='genome id b label co intact order family'.split())
assert len(a)==429
print(a.label.value_counts().head(20))
assert set(a[a.intact & a.label.eq('HTH_20,HTH_5,Rhodanese')].id)==set(ref.transporter)
a.to_csv('screen.tsv',sep='\t',index=False)
for mask in [a.label.map(alt),a.co&a.intact,~a.genome.isin(ref.genome),a.family.ne('')&a.order.ne('')&~a.family.isin(tax[ref.genome].str[4].str[3:])]:
 a=a.loc[a.index.intersection(mask[mask].index)]
 print(len(a),a.genome.nunique(),a.family.nunique(),a.order.nunique(),len(set(a.order)-set(mapped.order)))
print(a.groupby(['order','label']).size())
import subprocess
print(sorted(set(mapped.order)))
def write(ids,path):
 with open(path,'w') as w:
  for i in ids:print('>'+i,str(raw[i].seq).rstrip('*'),sep='\n',file=w)
write(ref.b,'ref.fa')
write([ref.b.iloc[0],*a.b],'queries.fa')
subprocess.run(['blastp','-query','queries.fa','-subject','ref.fa','-outfmt','6 qseqid sseqid pident length qlen slen qstart qend sstart send','-out','hits'],check=True)
close=set()
for line in open('hits'):
 i,j,p,_,q,s,u,v,w,x=line.split()
 if float(p)>=70 and int(v)-int(u)+1>=.8*int(q) and int(x)-int(w)+1>=.8*int(s):close.add(i)
assert ref.b.iloc[0] in close
a=a[~a.b.isin(close)]
print('distant',len(a),a.genome.nunique(),a.order.nunique())
if len(a)<30 or a.order.nunique()<10:quit()
a.to_csv('eligible.tsv',sep='\t',index=False)
write(a.b,'data.fa')
