import pandas as pd, subprocess as sp,gzip,random,collections
from pathlib import Path
df=pd.concat([pd.read_csv('../../P279/'+x+'.tsv',sep='\t') for x in ['discovery','evaluation']])
db={}
for entry in gzip.open('../members.gz','rt').read().split('>')[1:]:
 head,*seq=entry.splitlines()
 if ' # ' not in head:
  fam=head
  continue
 gene,start,end,strand,attrs=head.split(' # ')
 assert gene not in db
 db[gene]=(fam,int(end)-int(start)+1,int(strand),attrs,''.join(seq))
r=random.Random(280)
rows=[]
for genome,g in df.groupby('genome',sort=False):
 h=g.sort_values('pos')
 assert list(h.pos)==[-3,-2,-1,0] and h.strand.nunique()==1
 row=h.iloc[1]
 f,n,d,a,s=db[row.gene]
 assert (f,n,d)==(row.family,row.length,{'-':-1,'+':1}[row.strand]) and 'partial=00;' in a and n==3*(len(s)+1) and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
 rows.append(dict(row,sequence=s,aa=len(s)))
t=pd.DataFrame(rows)
assert len(t)==16
print('Distinct sequences',t.sequence.nunique())
with open('controls.fa','w') as fo:
 for i,s in enumerate(t.sequence):
  print('>'+str(i),s,'>reverse'+str(i),s[::-1],sep='\n',file=fo)
  for rep in range(100):
   b=list(s)
   for off in range(0,len(s),10):
    block=b[off:off+10]
    r.shuffle(block)
    b[off:off+10]=block
   print(f'>c{i}_{rep}',''.join(b),sep='\n',file=fo)
def fa(p):return dict(x.strip().splitlines() for x in Path(p).read_text().split('>')[1:])
assert fa('controls.fa')==fa('../all.fa') and len(fa('controls.fa'))==1632
assert Path('../model').read_bytes()==gzip.open('../PF04070.gz').read()
Path('hmm').write_bytes(Path('../model').read_bytes())
sp.run(['hmmpress','-f','hmm'],check=True)
sp.run(['hmmscan','--cut_ga','--max','--domtblout','domains','hmm','controls.fa'],check=True,stdout=open('scan.log','w'))
hits={}
for line in open('domains'):
 if line.startswith('#'):continue
 col=line.split()
 assert col[1]=='PF04070.19' and min(float(col[i]) for i in [7,13])>=25
 span=int(col[16])+1-int(col[15])
 if span>=42:
  assert col[3].isdigit()
  hits[int(col[3])]=span
t['positions']=t.index.map(hits).fillna(0).astype(int)
t['hit']=t.positions>0
print(t.groupby('family').agg({'aa':['min','max'],'hit':['sum','size'],'order':'nunique'}))
print(t[t.hit].order.value_counts(),t[t.hit].positions.value_counts())
print(pd.crosstab([t.pfam,t['product']],t.hit))
print(t[t.aa.between(70,75)].groupby('family').hit.agg(['size','sum']))
z=pd.read_csv('../results.tsv',sep='\t')
assert t.gene.equals(z.gene) and t.positions.equals(z.span)
