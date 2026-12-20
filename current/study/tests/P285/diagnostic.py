from run import *
with gzip.open('../P044/members.gz','rt') as h:
 next(h)
 seq={r.id:str(r.seq)[:35] for r in SeqIO.parse(h,'fasta')}
rng=random.Random(285)
d=pd.read_table('results.tsv')
d['early']=d.gene.map(seq).map(hit)
d['null']=[mean(hit(''.join(rng.sample(s,35))) for _ in range(1000)) for s in d.gene.map(seq)]
d.to_csv('early.tsv',sep='\t',index=False)
for b,x in d.groupby('ranked'):
 r=x.sort_values('gene').drop_duplicates('order')
 print(b,x.groupby(['early','hit']).size(),x.null.mean(),r.early.sum(),len(r))
for r in SeqIO.parse('../../literature/P285/controls/controls.fa','fasta'):
 print(r.id,score(str(r.seq)[:35]))
