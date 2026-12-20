import pandas as pd,gzip,re
from Bio import SeqIO
from pathlib import Path
p=Path('tests/P156')
def read(f):return pd.read_csv(f,sep='\t',dtype=str,keep_default_na=False)
x=read('../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz')
x=x[x.focal_family=='V57PRr2__self_SemiBin_108::V57PRr2_115942_2']
w=read('tests/P152/windows.tsv').query("hit=='True'").set_index('gene')
seq={r.id:r for r in SeqIO.parse(gzip.open('tests/P155/members.gz','rt'),'fasta') if r.seq}
def status(strand,t):
 if t is None:return 'missing'
 if t.strand!=strand:return 'opposite'
 if t.pfam in ['-','']:return 'unknown'
 return 'pair' if 'ArsA_ATPase' in t.pfam else 'other'
def extract(d):
 s=1 if d[0].strand=='+' else -1
 return d.get(-s),d.get(s),d.get(2*s)
from collections import namedtuple
Gene=namedtuple('Gene','strand pfam')
for sign,step in [('+',1),('-',-1)]:
 demo={step*i:Gene(sign,name) for i,name in enumerate(['DUF7990','ArsA_ATPase','ArsA_ATPase'])}
 demo[-step]=Gene(sign,'CstA')
 assert status(sign,extract(demo)[2])=='pair'
 demo[2*step]=Gene('-' if step==1 else '+','ArsA_ATPase')
 assert status(sign,extract(demo)[2])=='opposite'
rows=[]
for _,g in x.groupby(['genome','contig','focal_index']):
 d={int(t.offset):t for t in g.itertuples()}
 b=d[0];s=1 if b.strand=='+' else -1
 a,c,t=extract(d)
 if not (a and c and a.strand==b.strand==c.strand and 'CstA' in a.pfam and 'ArsA_ATPase' in c.pfam):continue
 if not rows:
  assert status(b.strand,c)=='pair' and status('+' if s==-1 else '-',c)=='opposite'
  print('pilot',b.gene,c.gene,status(b.strand,t))
 assert c.family==w.at[b.gene,'down']
 r=seq[c.gene];h=r.description.split(' # ')
 assert h[1:4]==[c.start,c.end,str(s)]
 L=len(r.seq.rstrip('*'));assert L*3+3==int(c.end)-int(c.start)+1 or L*3==int(c.end)-int(c.start)+1
 rows.append(dict(focal=b.gene,gene=c.gene,order=w.at[b.gene,'order'],length=L,partial=re.search('partial=(..)',h[-1])[1],second=t.gene if t else '',span=int(t.end)-int(t.start)+1 if t else '',pfam=t.pfam if t else '',status=status(b.strand,t)))
z=pd.DataFrame(rows).sort_values('gene')
assert sorted(z.focal)==sorted(w.index)
z.to_csv(p/'calls.tsv',sep='\t',index=False)
for y in [z,z[z.order!='o__'].drop_duplicates('order')]:
 print(len(y),y.status.value_counts(),y.groupby('partial').length.agg(['min','median','max','size']))
print(z[z.status=='pair'].head())
n=z.status.value_counts()
nums=dict(total=len(z),low=min(z.length),high=max(z.length),mid=int(z.length.median()),opposite=n.opposite,other=n.other,unknown=n.unknown,missing=n.missing,uncertain=n.missing+n.unknown)
assert not (z.status=='pair').any() and set(z.partial)=={'00'}
(p/'numbers.tex').write_text(''.join('\\newcommand{\\arsa'+k+'}{'+str(v)+'}\n' for k,v in nums.items()))
