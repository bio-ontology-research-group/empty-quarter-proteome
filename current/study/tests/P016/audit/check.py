from Bio import SeqIO
from Bio.SeqUtils import seq1
import pandas as pd
import collections as co
import gzip
chains=co.defaultdict(str)
for row in open('../../../literature/P016/model.cif'):
 a=row.split()
 if a and a[0]=='ATOM' and a[3]=='CA': chains[a[6]]+=seq1(a[5])
refs={f.qualifiers['locus_tag'][0]:str(f.translate(SeqIO.read('../../../literature/P016/ortiz/ref.gb','genbank').seq)) for f in SeqIO.read('../../../literature/P016/ortiz/ref.gb','genbank').features if f.type=='CDS' and 'SAMN00120144_205' in f.qualifiers['locus_tag'][0]}
q={p.id:str(p.seq) for p in SeqIO.parse('../anchors.fa','fasta')}
for k in 'ABCDE':
 print(k,len(chains[k]),[(r,len(s)) for r,s in refs.items() if s.startswith(chains[k])])
 assert q[k]==chains[k]
 for n in range(199):
  for i in range(0,len(q[k]),10):
   assert sorted(q[k][i:i+10])==sorted(q[k+str(n)][i:i+10])
panel={p.id:str(p.seq) for p in SeqIO.parse('../panel.fa','fasta')}
labels=pd.read_table('../../P015/labels.tsv').set_index('gene')
assert len(panel)==751 and set(labels.index)==set(panel)
for p in SeqIO.parse(gzip.open('../../P015/members.gz','rt'),'fasta'):
 if not p.seq: fam=p.id
 elif p.id in panel:
  assert str(p.seq).rstrip('*')==panel.pop(p.id) and labels.loc[p.id,'family']==fam
assert not panel
tax=pd.read_table('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv').set_index('genome').canonical_gtdb_r232_classification.str.split(';').str[3]
for filename in ['hits','unmasked']:
 print(filename)
 h=pd.read_table('../'+filename+'.tsv',names='q gene id qs qe ql ss se sl ev bits'.split()).join(labels,on='gene')
 h['order']=h.genome.map(tax)
 assert not h.duplicated(['q','gene']).any()
 obs=h[h.q.str.len()==1]
 for k in 'ABCDE':
  r=obs[obs.q==k]
  best=r.loc[r.bits.idxmax()]
  null=h[(h.q.str.len()>1)&h.q.str.startswith(k)].groupby('q').bits.max()
  alt=obs[(obs.q!=k)&(obs.family==best.family)].bits.max()
  passes=r[(r.ev<=1e-5)&(r.id>=30)&((r.qe-r.qs+1)*10>=7*r.ql)&((r.se-r.ss+1)*10>=7*r.sl)]
  print(k,best.family,best.bits,'alt',alt,'shuffle',null.max(),(null>=best.bits).sum(),'pass',len(passes),'complete',passes.complete.sum())
  for fam,t in passes[passes.complete==1].groupby('family'):
   print(fam,len(t),t.order.value_counts(dropna=False).to_dict())
 eligible=obs[(obs.ev<=1e-5)&(obs.id>=30)&((obs.qe-obs.qs+1)*10>=7*obs.ql)&((obs.se-obs.ss+1)*10>=7*obs.sl)]
 ids=set(zip(eligible.q,eligible.gene))
 if filename=='hits': primary=ids
 else: print('lost primary hits',primary-ids)
 print('unique',eligible.gene.nunique(),eligible.genome.nunique(),eligible.order.nunique())
