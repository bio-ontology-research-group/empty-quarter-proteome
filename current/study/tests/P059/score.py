from Bio import SeqIO
from collections import defaultdict
import pandas as pd,numpy as np,gzip,sys,subprocess
lines=open('rh.hmm').readlines()
j=28+3*68
t=lines[j].split()
assert t[0]=='69'
lines[j]=' '.join([t[0]]+lines[25].split()[1:]+t[21:])+'\n'
open('mask.hmm','w').writelines(lines)
def score(seq,p):
 fn=p+'.fa'
 with open(fn,'w') as f:
  for i,s in seq.items():print('>'+i,s,'>rev'+i,s[::-1],sep='\n',file=f)
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',p+'.dom','rh.hmm',fn],stdout=subprocess.DEVNULL,check=True)
 hits=defaultdict(list)
 for l in open(p+'.dom'):
  if l.startswith('#'):continue
  t=l.split();hits[t[0]].append(int(t[16])-int(t[15])+1)
 print('reversed hits',sum(i.startswith('rev') for i in hits))
 maps=[]
 for model in ['rh','mask']:
  path=p+model+'.sto'
  with open(path,'w') as f:subprocess.run(['hmmalign',model+'.hmm',fn],stdout=f,check=True)
  rf='';al=defaultdict(str);pp=defaultdict(str)
  for line in open(path):
   t=line.split()
   if line.startswith('#=GC RF '):rf+=t[-1]
   elif line.startswith('#=GR'):pp[t[1]]+=t[-1]
   elif len(t)==2 and not line.startswith('#'):al[t[0]]+=t[1]
  idx=[j for j,x in enumerate(rf) if x=='x']
  maps.append({i:[sum(x.isalpha() for x in s[:j+1]) if s[j].isupper() and (c!=69 or pp[i][j] in '89*') else 0 for c in (66,69,80) for j in [idx[c-1]]] for i,s in al.items()})
 out={}
 for i,s in seq.items():
  a,b=maps[0][i],maps[1][i]
  span=hits[i][0] if len(hits[i])==1 else 0
  site=s[a[1]-1] if a[1] and a[1]==b[1] and span>=70 else '-'
  interval=s[a[0]-1:a[2]+0] if a==b and min(a)>0 else ''
  out[i]=(span,site,interval,'C' in s,str(a),str(b))
 return out
if len(sys.argv)==1:
 d=score({s.id:str(s.seq) for s in SeqIO.parse('refs.fa','fasta')},'pilot')
 print(d)
 assert all(x[1]=='C' and x[4].split(', ')[1]=='81' for x in d.values())
 quit()
l=pd.read_csv('loci',sep='\t')
tax=pd.read_csv('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',sep='\t').set_index('genome')
raw={r.id:r for r in SeqIO.parse(gzip.open('members.gz','rt'),'fasta')}
pairs=[];seq={};marg=[0,0]
for (g,c,n),a in l.groupby(['genome','contig','focal_index']):
 w=a.set_index('offset')
 z=w.loc[0];k=-1 if z.strand=='+' else 1
 ok=[x in w.index and w.loc[x].pfam==s for x,s in [(2*k,'HTH_20,HTH_5,Rhodanese'),(k,'Lactamase_B,Rhodanese')]]
 marg=np.add(marg,ok)
 if not all(ok):continue
 t=tax.loc[g];o=t.canonical_gtdb_r232_classification.split(';')[3][3:]
 rows=[w.loc[x] for x in (2*k,k,0)]
 for r in rows:assert raw[r.gene].description.split()[2:5:2]==[str(r.start),str(r.end)]
 ss=[str(raw[r.gene].seq).rstrip('*') for r in rows]
 good=all('partial=00' in raw[r.gene].description and not set(s)-set('ACDEFGHIKLMNPQRSTVWY') for r,s in zip(rows,ss))
 pairs.append([g,o,t.checkm_completeness>=90 and t.contamination<=5,good,*[r.gene for r in rows]])
 if good and o:seq.update({r.gene:s for r,s in zip(rows[:2],ss)})
a=pd.DataFrame(pairs,columns='genome order quality complete h b transporter'.split())
a.to_csv('pairs.tsv',sep='\t',index=False)
print('marginal joint complete',marg,len(a),sum(a.complete))
a=a[a.complete & a.order.ne('')].copy()
d=score(seq,'data')
for key in 'hb':
 for j,col in enumerate('span site interval any orig masked'.split()):a[key+col]=a[key].map(lambda i:d[i][j])
a['mapped']=a.hsite.ne('-') & a.bsite.ne('-') & (abs(a.hspan-a.bspan)<=20)
a['extra']=a.hinterval.str.len()-a.binterval.str.len()
a.to_csv('calls.tsv',sep='\t',index=False)
print('eligible',len(a),a.order.nunique(),a[['hany','bany']].sum(),pd.crosstab(a.hsite,a.bsite))
for key in 'hb':
 print(key,a[key+'span'].gt(0).sum(),a[key+'span'].ge(70).sum())
m=a[a.mapped];print('mapped',len(m),m.genome.nunique(),m.order.nunique(),pd.crosstab(m.hsite,m.bsite))
print(m.groupby('order').quality.agg(['size','sum']))
cc=m[m.hsite.eq('C')&m.bsite.eq('C')]
s=cc[cc.hinterval.ne('') & cc.binterval.ne('')]
print('spacing',s.extra.value_counts())
assert m.genome.nunique()<30 and len(m)<.6*len(a)
